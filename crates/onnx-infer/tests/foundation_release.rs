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
        assert!(close(rt[0], want_rt, 1e-3), "{case} RT {} vs {want_rt}", rt[0]);
        assert!(close(ccs[0], want_ccs, 1e-3), "{case} CCS {} vs {want_ccs}", ccs[0]);
        assert!(close(rt_b[i], rt[0], 1e-4), "{case} batch RT {} vs {}", rt_b[i], rt[0]);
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
