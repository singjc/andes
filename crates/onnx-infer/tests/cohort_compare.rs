//! Cohort comparison harness: andes-rt, andes-ms2 and Foundation ONNX artifacts predict every
//! record of a redeem F2 scorecard `meta.tsv`; predictions and timings go to `COHORT_OUT`.
//!
//! Env (all required, else skipped; run with `--features ort --release -- --ignored --nocapture`):
//! - `COHORT_META`: F2 `meta.tsv` (sequence, mods as `C3:UniMod:4`, charge, precursor m/z,
//!   NCE, structured `context_key`).
//! - `COHORT_OUT`: output directory.
//! - `ANDES_RESOURCES`: directory with `andes_rt.artn` and `andes_ms2.ams2`.
//! - `FOUNDATION_MODELS`: `label=dir,...` of Foundation export directories.
//! - `COHORT_SINGLE` (optional): only the single-threaded pass (predictions, no scaling timings).
//!
//! Each model also runs once single-threaded over the whole cohort (wall time) and once with
//! 8 workers (Andes scheduler style: work-stealing over length buckets of 32).

use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use onnx_infer::predictors::form::{parse_peptide, Form};
use onnx_infer::predictors::{
    parse_instrument_contexts, resolve_instrument_context, Engine, Foundation, NativeMs2, NativeRt,
    PrecursorContext, Predictor, RedeemFoundationFeaturizer,
};
use onnx_infer::{BackendKind, BackendOptions, OnnxSession};

struct Rec {
    id: String,
    form: Form,
    ctx: PrecursorContext,
    /// andes-ms2 run conditions derived from the structured context.
    activation: &'static str,
    instrument: String,
}

fn unimod_mass(id: &str) -> Option<f64> {
    Some(match id {
        "4" => 57.021464,
        "35" => 15.994915,
        "1" => 42.010565,
        "21" => 79.966331,
        "121" => 114.042927,
        "7" => 0.984016,
        "259" => 8.014199,
        "267" => 10.008269,
        _ => return None,
    })
}

/// andes-ms2 activation from a structured context key (`instrument|activation[|ms2=analyzer]`).
fn activation(key: &str) -> &'static str {
    let parts: Vec<&str> = key.split('|').collect();
    let act = parts.get(1).copied().unwrap_or("");
    let analyzer = parts
        .iter()
        .find_map(|p| p.strip_prefix("ms2="))
        .unwrap_or("");
    let tof = key.to_lowercase().contains("tims") || key.to_lowercase().contains("tof");
    match act {
        _ if tof => "unknown",
        "hcd" if analyzer == "iontrap" => "HCD-ITMS",
        "hcd" if analyzer == "astral" || key.contains("Astral") => "HCD-ASTMS",
        "hcd" => "HCD-FTMS",
        "resonance_cid" | "cid" if analyzer == "orbitrap" => "CID-FTMS",
        "resonance_cid" | "cid" => "CID-ITMS",
        _ => "unknown",
    }
}

fn read_meta(path: &Path, vocab: &HashMap<String, u32>) -> (Vec<Rec>, usize) {
    let text = std::fs::read_to_string(path).expect("meta.tsv");
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
    let (id, seq, mods, charge, nce, mz, key, cnce) = (
        col("corpus_record_index"),
        col("sequence"),
        col("modifications"),
        col("charge"),
        col("nce"),
        col("precursor_mz"),
        col("context_key"),
        col("context_nce"),
    );
    let (mut out, mut skipped) = (Vec::new(), 0);
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        let s = f[seq];
        let mut per_res = vec![0.0f64; s.len()];
        let mut nterm = 0.0;
        let mut ok = true;
        if f[mods] != "-" {
            for m in f[mods].split(';') {
                let (site, rest) = m.split_once(':').unwrap();
                let mass = match rest.strip_prefix("UniMod:") {
                    Some(u) => unimod_mass(u),
                    None => rest.parse::<f64>().ok(),
                };
                let Some(mass) = mass else {
                    ok = false;
                    break;
                };
                match site {
                    "Nterm" => nterm += mass,
                    "Cterm" => ok = false,
                    s => per_res[s[1..].parse::<usize>().unwrap() - 1] += mass,
                }
            }
        }
        let mut body = String::new();
        for (i, c) in s.chars().enumerate() {
            body.push(c);
            if i == 0 && nterm != 0.0 {
                body.push_str(&format!("+{nterm:.5}"));
            }
            if per_res[i] != 0.0 {
                body.push_str(&format!("+{:.5}", per_res[i]));
            }
        }
        let flank = if nterm != 0.0 { "_" } else { "K" };
        let parsed = ok
            .then(|| parse_peptide(&format!("{flank}.{body}.A")))
            .flatten();
        let Some((form, _)) = parsed else {
            skipped += 1;
            continue;
        };
        let num = |i: usize| f[i].parse::<f32>().ok().filter(|v| v.is_finite());
        let k = f[key];
        out.push(Rec {
            id: f[id].to_string(),
            form,
            ctx: PrecursorContext {
                charge: num(charge).map(|v| v as i32),
                precursor_mz: num(mz),
                nce: num(cnce).or_else(|| num(nce)),
                instrument_id: (k != "NA")
                    .then(|| resolve_instrument_context(vocab, k))
                    .flatten()
                    .filter(|&v| v != 0),
            },
            activation: activation(k),
            instrument: k
                .split('|')
                .next()
                .unwrap_or("")
                .trim_start_matches("series:")
                .trim_start_matches("vendor:")
                .replace('_', " "),
        });
    }
    (out, skipped)
}

fn engine(threads: usize) -> Engine {
    Engine {
        kind: BackendKind::Ort,
        opts: BackendOptions {
            intra_threads: threads,
            ..Default::default()
        },
    }
}

/// Length buckets of at most `batch`, ascending length (the Andes scheduler's grouping).
fn jobs(recs: &[Rec], batch: usize) -> Vec<Vec<usize>> {
    let mut by: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for (i, r) in recs.iter().enumerate() {
        by.entry(r.form.seq.len()).or_default().push(i);
    }
    by.into_values()
        .flat_map(|ix| ix.chunks(batch).map(<[usize]>::to_vec).collect::<Vec<_>>())
        .collect()
}

#[derive(Clone, Default)]
struct Pred {
    rt: f32,
    ccs: f32,
    /// `[b_z1, b_z2, y_z1, y_z2]` per cleavage.
    ms2: Vec<f32>,
}

/// Run `work` over `jobs` on `workers` threads and scatter results back by record index.
fn run<S: Send>(
    n: usize,
    jobs: &[Vec<usize>],
    workers: usize,
    make_state: impl Fn() -> S,
    work: impl Fn(&mut S, &[usize]) -> Vec<Pred> + Sync,
) -> (Vec<Pred>, f64) {
    let next = AtomicUsize::new(0);
    let out = Mutex::new(vec![Pred::default(); n]);
    let states: Vec<S> = (0..workers).map(|_| make_state()).collect();
    let t = Instant::now();
    std::thread::scope(|sc| {
        for mut st in states {
            let (next, out, work) = (&next, &out, &work);
            sc.spawn(move || loop {
                let j = next.fetch_add(1, Ordering::Relaxed);
                if j >= jobs.len() {
                    break;
                }
                let v = work(&mut st, &jobs[j]);
                let mut g = out.lock().unwrap();
                for (&i, p) in jobs[j].iter().zip(v) {
                    g[i] = p;
                }
            });
        }
    });
    let secs = t.elapsed().as_secs_f64();
    (out.into_inner().unwrap(), secs)
}

fn write_preds(dir: &Path, label: &str, recs: &[Rec], preds: &[Pred]) {
    let mut f = std::io::BufWriter::new(
        std::fs::File::create(dir.join(format!("pred_{label}.tsv"))).unwrap(),
    );
    writeln!(f, "corpus_record_index\trt\tccs\tms2").unwrap();
    for (r, p) in recs.iter().zip(preds) {
        let ms2: Vec<String> = p.ms2.iter().map(|v| format!("{v:.6}")).collect();
        writeln!(f, "{}\t{}\t{}\t{}", r.id, p.rt, p.ccs, ms2.join(",")).unwrap();
    }
}

/// `((rt mean, rt sd), (ccs mean, ccs sd))` from redeem's `manifest.json`.
fn normalization(dir: &Path) -> ((f32, f32), (f32, f32)) {
    let m: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("manifest.json")).unwrap()).unwrap();
    let get = |k: &str| {
        let t = &m["target_normalization"][k];
        (
            t["mean"].as_f64().unwrap() as f32,
            t["standard_deviation"].as_f64().unwrap() as f32,
        )
    };
    (get("rt"), get("ccs"))
}

/// Summed featurize / session-run time across workers (CPU-seconds, not wall).
static FEAT_NS: AtomicUsize = AtomicUsize::new(0);
static RUN_NS: AtomicUsize = AtomicUsize::new(0);

fn foundation_batch(
    norm: ((f32, f32), (f32, f32)),
    s: &mut OnnxSession,
    recs: &[Rec],
    ix: &[usize],
) -> Vec<Pred> {
    let forms: Vec<&Form> = ix.iter().map(|&i| &recs[i].form).collect();
    let ctx: Vec<PrecursorContext> = ix.iter().map(|&i| recs[i].ctx.clone()).collect();
    let width = forms.iter().map(|f| f.seq.len()).max().unwrap().max(2);
    let mut config = redeem_foundation_featurizer::FoundationFeaturizerConfig::default();
    config.max_sequence_len = width;
    let t0 = Instant::now();
    let batch = RedeemFoundationFeaturizer::new(config)
        .unwrap()
        .featurize_with_context(&forms, &ctx)
        .unwrap();
    let t1 = Instant::now();
    let out = s.run(&batch.inputs).unwrap();
    FEAT_NS.fetch_add((t1 - t0).as_nanos() as usize, Ordering::Relaxed);
    RUN_NS.fetch_add(t1.elapsed().as_nanos() as usize, Ordering::Relaxed);
    let get = |n: &str| out.iter().find(|t| t.name == n).unwrap();
    let (rt, ccs, ms2) = (get("rt"), get("ccs"), get("ms2"));
    let (rt_ms, ccs_ms) = norm;
    (0..forms.len())
        .map(|r| {
            let n = forms[r].seq.len();
            let mut v = Vec::with_capacity((n - 1) * 4);
            for k in 0..n - 1 {
                let base = (r * (width - 1) + k) * 8;
                v.extend_from_slice(&ms2.data[base..base + 4]);
            }
            Pred {
                rt: rt.data[r] * rt_ms.1 + rt_ms.0,
                ccs: ccs.data[r] * ccs_ms.1 + ccs_ms.0,
                ms2: v,
            }
        })
        .collect()
}

#[test]
#[ignore]
fn cohort_predict_and_time() {
    let (Some(meta), Some(out), Some(res), Some(models)) = (
        std::env::var_os("COHORT_META"),
        std::env::var_os("COHORT_OUT"),
        std::env::var_os("ANDES_RESOURCES"),
        std::env::var("FOUNDATION_MODELS").ok(),
    ) else {
        eprintln!("skipped: set COHORT_META, COHORT_OUT, ANDES_RESOURCES, FOUNDATION_MODELS");
        return;
    };
    let (out, res) = (PathBuf::from(out), PathBuf::from(res));
    std::fs::create_dir_all(&out).unwrap();
    let models: Vec<(String, PathBuf)> = models
        .split(',')
        .map(|m| {
            let (l, d) = m.split_once('=').unwrap();
            (l.to_string(), PathBuf::from(d))
        })
        .collect();
    let vocab = parse_instrument_contexts(
        &std::fs::read_to_string(models[0].1.join("instrument_contexts.tsv")).unwrap(),
    );
    let (recs, skipped) = read_meta(Path::new(&meta), &vocab);
    let n = recs.len();
    let mut timing =
        std::io::BufWriter::new(std::fs::File::create(out.join("timing.tsv")).unwrap());
    writeln!(
        timing,
        "model\toutputs\tpeptides\tworkers\tseconds\tpeptides_per_second"
    )
    .unwrap();
    eprintln!("records={n} skipped_unparseable={skipped}");
    let mut log = |label: &str, outputs: &str, w: usize, secs: f64| {
        writeln!(
            timing,
            "{label}\t{outputs}\t{n}\t{w}\t{secs:.3}\t{:.1}",
            n as f64 / secs
        )
        .unwrap();
        eprintln!(
            "{label} [{outputs}] workers={w} {secs:.2}s {:.1} pep/s",
            n as f64 / secs
        );
    };
    let jb = jobs(&recs, 32);

    // andes-rt: one model shared read-only by every worker.
    let rt_model = NativeRt::load(&res.join("andes_rt.artn")).unwrap();
    for w in [1usize, 8] {
        let (p, secs) = run(
            n,
            &jb,
            w,
            || (),
            |_, ix| {
                let forms: Vec<&Form> = ix.iter().map(|&i| &recs[i].form).collect();
                let rt = rt_model.rt(&mut [], &forms).unwrap();
                rt.into_iter()
                    .map(|rt| Pred {
                        rt,
                        ..Default::default()
                    })
                    .collect()
            },
        );
        log("andes_rt", "rt", w, secs);
        if w == 1 {
            write_preds(&out, "andes_rt", &recs, &p);
        }
    }

    // andes-ms2: one model per (NCE, activation, instrument) run condition, as Andes builds per run.
    let ms2_bytes = std::fs::read(res.join("andes_ms2.ams2")).unwrap();
    let cond_key = |r: &Rec| {
        (
            r.ctx.nce.map(|v| (v * 100.0).round() as i64),
            r.activation,
            r.instrument.clone(),
        )
    };
    let mut ms2_models: HashMap<(Option<i64>, &'static str, String), NativeMs2> = HashMap::new();
    for r in &recs {
        ms2_models.entry(cond_key(r)).or_insert_with(|| {
            NativeMs2::from_bytes(&ms2_bytes, r.ctx.nce, r.activation, &r.instrument).unwrap()
        });
    }
    let ms2_jobs: Vec<Vec<usize>> = {
        // Bucket by run condition too, so each job uses one model.
        let mut by: std::collections::BTreeMap<String, Vec<usize>> = Default::default();
        for (i, r) in recs.iter().enumerate() {
            by.entry(format!("{:?}", cond_key(r))).or_default().push(i);
        }
        by.into_values()
            .flat_map(|ix| ix.chunks(32).map(<[usize]>::to_vec).collect::<Vec<_>>())
            .collect()
    };
    for w in [1usize, 8] {
        let (p, secs) = run(
            n,
            &ms2_jobs,
            w,
            || (),
            |_, ix| {
                let m = &ms2_models[&cond_key(&recs[ix[0]])];
                ix.iter()
                    .map(|&i| {
                        let r = &recs[i];
                        let z = r.ctx.charge.unwrap_or(2).clamp(1, 6) as u8;
                        if !m.supports_ms2(&r.form, z) {
                            return Pred::default();
                        }
                        let ms2 = m.ms2(&mut [], &[(&r.form, z)]).unwrap().remove(0);
                        Pred {
                            ms2,
                            ..Default::default()
                        }
                    })
                    .collect()
            },
        );
        log("andes_ms2", "ms2", w, secs);
        if w == 1 {
            write_preds(&out, "andes_ms2", &recs, &p);
        }
    }

    // Foundation ONNX: RT + CCS + MS2 from one forward pass per batch.
    for (label, dir) in &models {
        // 1 worker x 1 intra-op thread; 8 workers x 1 thread (Andes scheduler); 1 worker x 8 threads.
        // `COHORT_SINGLE=1`: predictions only (one 1x1 pass), no multi-thread timings.
        let configs: &[(usize, usize)] = if std::env::var_os("COHORT_SINGLE").is_some() {
            &[(1, 1)]
        } else {
            &[(1, 1), (8, 1), (1, 8)]
        };
        for &(w, intra) in configs {
            let p = Foundation::with(dir, engine(intra), true, true, Some(30.0)).unwrap();
            let master = p.sessions().unwrap().remove(0);
            let norm = normalization(dir);
            let (preds, secs) = run(
                n,
                &jb,
                w,
                || master.share().unwrap(),
                |s, ix| foundation_batch(norm, s, &recs, ix),
            );
            log(label, "rt+ccs+ms2", w * intra, secs);
            eprintln!(
                "  {label} w={w} intra={intra} featurize={:.1}s run={:.1}s (summed over workers)",
                FEAT_NS.swap(0, Ordering::Relaxed) as f64 * 1e-9,
                RUN_NS.swap(0, Ordering::Relaxed) as f64 * 1e-9
            );
            if w == 1 && intra == 1 {
                write_preds(&out, label, &recs, &preds);
            }
        }
    }
}
