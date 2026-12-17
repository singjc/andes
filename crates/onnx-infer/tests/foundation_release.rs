//! Released redeem Foundation artifact (dynamic sequence length) against redeem's candle fixtures.
//!
//! Runs only with both variables set (and `--features ort`):
//! - `ANDES_FOUNDATION_DIR`: export directory with `model.onnx` and redeem's `manifest.json`
//!   (no `foundation.json` needed).
//! - `FOUNDATION_EXPECTED_DIR`: `foundation_fixture_expected` output for the same checkpoint
//!   (`expected.tsv` plus `<case>/ms2.tsv`), from `redeem-foundation-featurizer/fixtures/cases.tsv`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use onnx_infer::predictors::form::{parse_peptide, Form};
use onnx_infer::predictors::{
    Engine, Foundation, PrecursorContext, Predictor, RedeemFoundationFeaturizer,
};
use onnx_infer::{BackendKind, BackendOptions};

fn form(s: &str) -> Form {
    parse_peptide(s).expect("andes peptide").0
}

/// The fixture cases of `redeem-foundation-featurizer/fixtures/cases.tsv` as andes peptides.
fn cases() -> Vec<(&'static str, Form, PrecursorContext)> {
    let ctx = |charge, mz, nce, inst| PrecursorContext {
        charge,
        precursor_mz: mz,
        nce,
        instrument_id: inst,
    };
    vec![
        (
            "unmodified_peptide",
            form("K.PEPTIDE.A"),
            ctx(Some(2), Some(799.4), Some(30.0), None),
        ),
        (
            "canonical_residue_mods",
            form("K.AC+57.02146M+15.99491.A"),
            ctx(Some(3), Some(512.2), Some(27.5), Some(2)),
        ),
        (
            "terminal_acetylation",
            form("_.P+42.01056EPTIDE.A"),
            ctx(Some(2), Some(820.5), Some(30.0), Some(1)),
        ),
    ]
    // `open_mass_and_unknown_context` uses an open mass shift, which andes peptides cannot carry.
}

fn env_dirs() -> Option<(PathBuf, PathBuf)> {
    let dir = std::env::var_os("ANDES_FOUNDATION_DIR")?;
    let expected = std::env::var_os("FOUNDATION_EXPECTED_DIR")?;
    Some((dir.into(), expected.into()))
}

fn engine(threads: usize) -> Engine {
    let opts = BackendOptions {
        intra_threads: threads,
        ..Default::default()
    };
    Engine {
        kind: BackendKind::Ort,
        opts,
    }
}

/// `case_id -> (rt, ccs)` from `expected.tsv`.
fn expected_rt_ccs(dir: &Path) -> HashMap<String, (f32, f32)> {
    let text = std::fs::read_to_string(dir.join("expected.tsv")).expect("expected.tsv");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
    let (id, rt, ccs) = (col("case_id"), col("rt"), col("ccs"));
    lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[id].to_string(),
                (f[rt].parse().unwrap(), f[ccs].parse().unwrap()),
            )
        })
        .collect()
}

/// `(cleavage, channel) -> normalized intensity` from `<case>/ms2.tsv`.
fn expected_ms2(dir: &Path, case: &str) -> HashMap<(usize, usize), f32> {
    let text = std::fs::read_to_string(dir.join(case).join("ms2.tsv")).expect("ms2.tsv");
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                (f[0].parse().unwrap(), f[1].parse().unwrap()),
                f[2].parse().unwrap(),
            )
        })
        .collect()
}

fn close(a: f32, b: f32, tol: f32) -> bool {
    (a - b).abs() <= tol * b.abs().max(1.0)
}

#[test]
fn release_artifact_matches_candle_fixtures() {
    let Some((dir, expected_dir)) = env_dirs() else {
        eprintln!("skipped: set ANDES_FOUNDATION_DIR and FOUNDATION_EXPECTED_DIR");
        return;
    };
    let p = Foundation::with(&dir, engine(1), true, true, Some(30.0)).expect("load");
    let mut s = p.sessions().unwrap();
    let expected = expected_rt_ccs(&expected_dir);
    let cases = cases();

    // RT and CCS: each case alone, then all in one mixed-length batch (lengths 7/3/7).
    let forms: Vec<&Form> = cases.iter().map(|(_, f, _)| f).collect();
    let ctx: Vec<PrecursorContext> = cases.iter().map(|(_, _, c)| c.clone()).collect();
    let (rt_b, ccs_b) = p.rt_ccs(&mut s[0], &forms, &ctx).unwrap();
    for (i, (case, f, c)) in cases.iter().enumerate() {
        let (rt, ccs) = p.rt_ccs(&mut s[0], &[f], &[c.clone()]).unwrap();
        let (want_rt, want_ccs) = expected[*case];
        eprintln!(
            "{case}: rt {} (want {want_rt}) ccs {} (want {want_ccs})",
            rt[0], ccs[0]
        );
        assert!(
            close(rt[0], want_rt, 1e-3),
            "{case} RT {} vs {want_rt}",
            rt[0]
        );
        assert!(
            close(ccs[0], want_ccs, 1e-3),
            "{case} CCS {} vs {want_ccs}",
            ccs[0]
        );
        assert!(
            close(rt_b[i], rt[0], 1e-4),
            "{case} batch RT {} vs {}",
            rt_b[i],
            rt[0]
        );
        assert!(close(ccs_b[i], ccs[0], 1e-4), "{case} batch CCS");
    }

    // MS2: andes featurization at batch-max width, all channels of the valid cleavages.
    let width = forms.iter().map(|f| f.seq.len()).max().unwrap();
    let mut config = redeem_foundation_featurizer::FoundationFeaturizerConfig::default();
    config.max_sequence_len = width;
    let featurizer = RedeemFoundationFeaturizer::new(config).unwrap();
    let batch = featurizer.featurize_with_context(&forms, &ctx).unwrap();
    let out = s[0].run(&batch.inputs).unwrap();
    let ms2 = out.iter().find(|t| t.name == "ms2").expect("ms2 output");
    assert_eq!(ms2.shape, vec![forms.len(), width - 1, 8]);
    let mut worst = 0f32;
    for (i, (case, f, _)) in cases.iter().enumerate() {
        let want = expected_ms2(&expected_dir, case);
        for k in 0..f.seq.len() - 1 {
            for c in 0..8 {
                let got = ms2.data[(i * (width - 1) + k) * 8 + c];
                let w = want[&(k, c)];
                worst = worst.max((got - w).abs());
                assert!((got - w).abs() < 1e-4, "{case} ms2[{k},{c}] {got} vs {w}");
            }
        }
    }
    eprintln!("MS2 max abs diff {worst:e}");

    // The predictor MS2 path keeps one row of b1/b2/y1/y2 per cleavage at runtime width.
    let items: Vec<(&Form, u8)> = forms.iter().map(|f| (*f, 2u8)).collect();
    let rows = p.ms2(&mut s, &items).unwrap();
    for ((f, _), r) in items.iter().zip(&rows) {
        assert_eq!(r.len(), (f.seq.len() - 1) * 4);
        assert!(r.iter().all(|x| x.is_finite()));
    }
}

/// Deterministic tryptic-like peptides, lengths 7..=25, ending in K or R.
fn synthetic_peptides(n: usize) -> Vec<Form> {
    const AA: &[u8] = b"ACDEFGHILMNPQSTVWY";
    let mut state = 0x2545F4914F6CDD1Du64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    (0..n)
        .map(|_| {
            let len = 7 + (next() % 19) as usize;
            let mut seq: String = (0..len - 1)
                .map(|_| AA[(next() % AA.len() as u64) as usize] as char)
                .collect();
            seq.push(if next() % 2 == 0 { 'K' } else { 'R' });
            form(&format!("K.{seq}.A"))
        })
        .collect()
}

/// Throughput of the joint RT/CCS/MS2 pass through andes's predictor API, in batches of 32
/// bucketed by length (as the andes scheduler does for dynamic models).
/// `cargo test -p onnx-infer --features ort --release --test foundation_release -- --ignored --nocapture`
#[test]
#[ignore]
fn release_artifact_throughput() {
    let Some(dir) = std::env::var_os("ANDES_FOUNDATION_DIR") else {
        eprintln!("skipped: set ANDES_FOUNDATION_DIR");
        return;
    };
    let dir = PathBuf::from(dir);
    let n: usize = std::env::var("FOUNDATION_BENCH_N")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2000);
    let peptides = synthetic_peptides(n);
    for threads in [1usize, 8] {
        let p = Foundation::with(&dir, engine(threads), true, true, Some(30.0)).unwrap();
        let mut s = p.sessions().unwrap();
        let mut items: Vec<(&Form, u8)> = peptides
            .iter()
            .enumerate()
            .map(|(i, f)| (f, 2 + (i % 2) as u8))
            .collect();
        items.sort_by_key(|(f, _)| p.batch_key(f));
        // Warm-up.
        p.ms2(&mut s, &items[..8]).unwrap();
        let start = std::time::Instant::now();
        for chunk in items.chunks(32) {
            let out = p.ms2(&mut s, chunk).unwrap();
            assert_eq!(out.len(), chunk.len());
        }
        let secs = start.elapsed().as_secs_f64();
        eprintln!(
            "threads={threads} peptides={n} batch=32 wall={secs:.2}s throughput={:.1} pep/s",
            n as f64 / secs
        );
    }
}

/// One stress case from redeem's `foundation_stress_cases.py` that andes peptides can express.
struct StressCase {
    id: String,
    form: Form,
    ctx: PrecursorContext,
}

/// Parse `cases.tsv` (0-based residue mods, `N-term:` acetyl). Open-mass rows are skipped because
/// andes peptides cannot carry them; rows andes cannot parse are counted and skipped.
fn stress_cases(path: &Path) -> (Vec<StressCase>, usize) {
    let text = std::fs::read_to_string(path).expect("stress cases.tsv");
    let mut skipped = 0;
    let mut out = Vec::new();
    for line in text.lines().skip(1).filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let seq = f[1];
        let mut per_res = vec![0.0f64; seq.len()];
        let mut nterm = 0.0f64;
        let mut open = false;
        for m in f[2].split(';').filter(|m| !m.is_empty()) {
            let parts: Vec<&str> = m.split(':').collect();
            let mass: f64 = parts.last().unwrap().parse().unwrap();
            match parts[0] {
                "N-term" => nterm += mass,
                _ if parts[1] == "mass" => open = true,
                site => per_res[site.parse::<usize>().unwrap()] += mass,
            }
        }
        if open {
            skipped += 1;
            continue;
        }
        let mut body = String::new();
        for (i, c) in seq.chars().enumerate() {
            body.push(c);
            if i == 0 && nterm != 0.0 {
                body.push_str(&format!("+{nterm:.5}"));
            }
            if per_res[i] != 0.0 {
                body.push_str(&format!("+{:.5}", per_res[i]));
            }
        }
        let flank = if nterm != 0.0 { "_" } else { "K" };
        let Some((form, _)) = parse_peptide(&format!("{flank}.{body}.A")) else {
            skipped += 1;
            continue;
        };
        let num = |i: usize| f[i].parse::<f32>().unwrap();
        let present = |i: usize| num(i + 1) != 0.0;
        out.push(StressCase {
            id: f[0].to_string(),
            form,
            ctx: PrecursorContext {
                charge: present(3).then(|| num(3) as i32),
                precursor_mz: present(5).then(|| num(5)),
                nce: present(7).then(|| num(7)),
                instrument_id: present(9).then(|| f[9].parse().unwrap()),
            },
        });
    }
    (out, skipped)
}

/// The andes scheduler's grouping (`dia::rt::batches`): indices bucketed by key, ascending key,
/// chunked to `batch`, input order kept inside a bucket.
fn bucketed_jobs(keys: impl Iterator<Item = usize>, batch: usize) -> Vec<Vec<usize>> {
    let mut by: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for (i, k) in keys.enumerate() {
        by.entry(k).or_default().push(i);
    }
    by.into_values()
        .flat_map(|ix| ix.chunks(batch).map(<[usize]>::to_vec).collect::<Vec<_>>())
        .collect()
}

/// Run `jobs` on `threads` shared sessions with a work-stealing counter and scatter results back
/// by index, as `dia::rt::run_parallel` does.
fn run_scattered<T: Clone + Send + Default>(
    master: &onnx_infer::OnnxSession,
    threads: usize,
    jobs: &[Vec<usize>],
    n: usize,
    work: impl Fn(&mut onnx_infer::OnnxSession, &[usize]) -> Vec<T> + Sync,
) -> Vec<T> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let next = AtomicUsize::new(0);
    let out = std::sync::Mutex::new(vec![T::default(); n]);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            let mut s = master.share().unwrap();
            let (next, out, work) = (&next, &out, &work);
            sc.spawn(move || loop {
                let j = next.fetch_add(1, Ordering::Relaxed);
                if j >= jobs.len() {
                    break;
                }
                let v = work(&mut s, &jobs[j]);
                assert_eq!(v.len(), jobs[j].len());
                let mut g = out.lock().unwrap();
                for (&i, x) in jobs[j].iter().zip(v) {
                    g[i] = x;
                }
            });
        }
    });
    out.into_inner().unwrap()
}

/// Many random peptides (lengths 2..=64, mods, charges, missing metadata, every instrument-id
/// class) in shuffled order, bucketed by `batch_key` and run on 4 threads with results scattered
/// back: RT, CCS and all 8 MS2 channels must match candle, and the bucketed path must equal
/// unbucketed mixed-length batches and the predictor MS2 path.
///
/// Needs `FOUNDATION_STRESS_DIR` with `cases.tsv` and `expected/` from
/// `foundation_fixture_expected <ckpt> cases.tsv expected` for the same checkpoint as
/// `ANDES_FOUNDATION_DIR`.
#[test]
fn stress_bucketed_and_mixed_batches_match_candle() {
    let (Some(dir), Some(stress)) = (
        std::env::var_os("ANDES_FOUNDATION_DIR"),
        std::env::var_os("FOUNDATION_STRESS_DIR"),
    ) else {
        eprintln!("skipped: set ANDES_FOUNDATION_DIR and FOUNDATION_STRESS_DIR");
        return;
    };
    let (dir, stress) = (PathBuf::from(dir), PathBuf::from(stress));
    let expected_dir = stress.join("expected");
    let (mut cases, skipped) = stress_cases(&stress.join("cases.tsv"));
    let p = Foundation::with(&dir, engine(1), true, true, Some(30.0)).expect("load");
    assert!(
        p.batch_key(&cases[0].form) == cases[0].form.seq.len(),
        "dynamic model buckets by length"
    );
    cases.retain(|c| p.supports_rt(&c.form));
    assert!(
        cases.len() >= 100,
        "only {} usable stress cases",
        cases.len()
    );
    // Deterministic shuffle so input order is unrelated to length.
    let mut state = 0x9E3779B97F4A7C15u64;
    for i in (1..cases.len()).rev() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        cases.swap(i, (state % (i as u64 + 1)) as usize);
    }
    let n = cases.len();
    let s = p.sessions().unwrap();
    let expected = expected_rt_ccs(&expected_dir);
    let jobs = bucketed_jobs(cases.iter().map(|c| p.batch_key(&c.form)), 16);
    // Every input index exactly once; each job one length; no job above the batch size.
    let mut seen = vec![0u8; n];
    for job in &jobs {
        assert!(job.len() <= 16);
        let len = cases[job[0]].form.seq.len();
        assert!(job.iter().all(|&i| cases[i].form.seq.len() == len));
        job.iter().for_each(|&i| seen[i] += 1);
    }
    assert!(seen.iter().all(|&c| c == 1), "jobs are not a permutation");

    let rt_ccs = |s: &mut onnx_infer::OnnxSession, ix: &[usize]| -> Vec<(f32, f32)> {
        let forms: Vec<&Form> = ix.iter().map(|&i| &cases[i].form).collect();
        let ctx: Vec<PrecursorContext> = ix.iter().map(|&i| cases[i].ctx.clone()).collect();
        let (rt, ccs) = p.rt_ccs(s, &forms, &ctx).unwrap();
        rt.into_iter().zip(ccs).collect()
    };
    let bucketed = run_scattered(&s[0], 4, &jobs, n, rt_ccs);
    let mixed_jobs: Vec<Vec<usize>> = (0..n)
        .collect::<Vec<_>>()
        .chunks(16)
        .map(<[usize]>::to_vec)
        .collect();
    let mixed = run_scattered(&s[0], 1, &mixed_jobs, n, rt_ccs);
    let (mut worst_rt, mut worst_ccs) = (0f32, 0f32);
    for (i, c) in cases.iter().enumerate() {
        let (want_rt, want_ccs) = expected[&c.id];
        let (rt, ccs) = bucketed[i];
        worst_rt = worst_rt.max((rt - want_rt).abs());
        worst_ccs = worst_ccs.max((ccs - want_ccs).abs());
        assert!(
            close(rt, want_rt, 1e-4),
            "{} RT {rt} vs candle {want_rt}",
            c.id
        );
        assert!(
            close(ccs, want_ccs, 1e-4),
            "{} CCS {ccs} vs candle {want_ccs}",
            c.id
        );
        assert!(
            close(mixed[i].0, rt, 1e-4) && close(mixed[i].1, ccs, 1e-4),
            "{} mixed vs bucketed",
            c.id
        );
    }

    // All 8 MS2 channels against candle, bucketed and scattered back.
    let ms2_full = |s: &mut onnx_infer::OnnxSession, ix: &[usize]| -> Vec<Vec<f32>> {
        let forms: Vec<&Form> = ix.iter().map(|&i| &cases[i].form).collect();
        let ctx: Vec<PrecursorContext> = ix.iter().map(|&i| cases[i].ctx.clone()).collect();
        let width = forms.iter().map(|f| f.seq.len()).max().unwrap().max(2);
        let mut config = redeem_foundation_featurizer::FoundationFeaturizerConfig::default();
        config.max_sequence_len = width;
        let batch = RedeemFoundationFeaturizer::new(config)
            .unwrap()
            .featurize_with_context(&forms, &ctx)
            .unwrap();
        let out = s.run(&batch.inputs).unwrap();
        let t = out.iter().find(|t| t.name == "ms2").unwrap();
        assert_eq!(t.shape, vec![forms.len(), width - 1, 8]);
        (0..forms.len())
            .map(|r| {
                t.data[r * (width - 1) * 8..(r * (width - 1) + forms[r].seq.len() - 1) * 8].to_vec()
            })
            .collect()
    };
    let ms2 = run_scattered(&s[0], 4, &jobs, n, ms2_full);
    let mut worst_ms2 = 0f32;
    for (i, c) in cases.iter().enumerate() {
        let want = expected_ms2(&expected_dir, &c.id);
        for k in 0..c.form.seq.len() - 1 {
            for ch in 0..8 {
                let (got, w) = (ms2[i][k * 8 + ch], want[&(k, ch)]);
                worst_ms2 = worst_ms2.max((got - w).abs());
                assert!(
                    (got - w).abs() < 1e-4,
                    "{} ms2[{k},{ch}] {got} vs candle {w}",
                    c.id
                );
            }
        }
    }

    // Predictor MS2 path (charge context, 4 ion channels): bucketed == mixed, row width per peptide.
    let items: Vec<(&Form, u8)> = cases
        .iter()
        .map(|c| (&c.form, c.ctx.charge.unwrap_or(2).clamp(1, 6) as u8))
        .filter(|(f, z)| p.supports_ms2(f, *z))
        .collect();
    let pred = |s: &mut onnx_infer::OnnxSession, ix: &[usize]| -> Vec<Vec<f32>> {
        let chunk: Vec<(&Form, u8)> = ix.iter().map(|&i| items[i]).collect();
        p.ms2(std::slice::from_mut(s), &chunk).unwrap()
    };
    let jobs2 = bucketed_jobs(items.iter().map(|(f, _)| p.batch_key(f)), 16);
    let mixed2: Vec<Vec<usize>> = (0..items.len())
        .collect::<Vec<_>>()
        .chunks(16)
        .map(<[usize]>::to_vec)
        .collect();
    let a = run_scattered(&s[0], 4, &jobs2, items.len(), pred);
    let b = run_scattered(&s[0], 1, &mixed2, items.len(), pred);
    for (i, (f, _)) in items.iter().enumerate() {
        assert_eq!(a[i].len(), (f.seq.len() - 1) * 4);
        assert!(
            a[i].iter().zip(&b[i]).all(|(x, y)| (x - y).abs() < 1e-5),
            "predictor MS2 bucketed vs mixed row {i}"
        );
    }
    let lens: Vec<usize> = cases.iter().map(|c| c.form.seq.len()).collect();
    eprintln!(
        "stress cases={n} skipped={skipped} lengths={}..={} jobs={} worst rt={worst_rt:e} ccs={worst_ccs:e} ms2={worst_ms2:e}",
        lens.iter().min().unwrap(),
        lens.iter().max().unwrap(),
        jobs.len()
    );
}
