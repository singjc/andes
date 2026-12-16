//! Foundation end-to-end: andes `Form` -> canonical featurizer -> ONNX -> RT.
//!
//! The artifact test runs only with `ANDES_FOUNDATION_ONNX=/path/to/foundation.onnx`
//! (`ANDES_FOUNDATION_BACKEND=ort` selects ONNX Runtime; tract otherwise). The v3 artifact
//! needs ort: tract 0.21 fails to optimize it (PushSliceUp).

use onnx_infer::predictors::form::{parse_peptide, Form};
use onnx_infer::predictors::{
    Engine, Foundation, FoundationFeaturizer, PrecursorContext, Predictor,
    RedeemFoundationFeaturizer, FOUNDATION_MANIFEST,
};
use onnx_infer::{BackendKind, BackendOptions};

const INPUTS: [&str; 13] = [
    "atom_features",
    "adjacency",
    "atom_mask",
    "residue_ids",
    "residue_mask",
    "charge",
    "charge_present",
    "precursor_mz",
    "precursor_mz_present",
    "nce",
    "nce_present",
    "instrument_ids",
    "instrument_present",
];

fn form(s: &str) -> Form {
    parse_peptide(s).expect("andes peptide").0
}

#[test]
fn featurizer_emits_the_foundation_contract() {
    let f = RedeemFoundationFeaturizer::new(Default::default()).unwrap();
    let batch = f
        .featurize(&form("K.M+15.99491C+57.02146PEPTIDEK.A"))
        .unwrap();
    let names: Vec<&str> = batch.inputs.iter().map(|t| t.name.as_str()).collect();
    assert_eq!(names, INPUTS);
    let ids = &batch.inputs[3];
    assert_eq!(ids.shape, vec![1, 64]);
    // M, C, P token ids; padding is 0.
    assert_eq!(&ids.data[..3], &[11.0, 2.0, 13.0]);
    assert_eq!(ids.data[10], 0.0);
    // Mods map to the residue they sit on (site k -> residue k-1).
    let p = RedeemFoundationFeaturizer::peptidoform(&form("_.M+42.01056+15.99491LRK.A"));
    let sites: Vec<_> = p
        .modifications
        .iter()
        .map(|m| (m.site, m.unimod_id))
        .collect();
    use redeem_foundation_featurizer::FoundationModificationSite as S;
    assert_eq!(sites, vec![(S::NTerm, Some(1)), (S::Residue(0), Some(35))]);
}

#[test]
fn instrument_id_zero_is_unknown() {
    let f = RedeemFoundationFeaturizer::new(Default::default()).unwrap();
    let pep = form("K.PEPTIDEK.A");
    let get = |ctx: PrecursorContext| {
        let b = f.featurize_with_context(&[&pep], &[ctx]).unwrap();
        let v = |n: &str| b.inputs.iter().find(|t| t.name == n).unwrap().data.clone();
        (
            v("instrument_ids"),
            v("instrument_present"),
            v("charge"),
            v("charge_present"),
        )
    };
    let unknown = get(PrecursorContext::default());
    assert_eq!(unknown, (vec![0.0], vec![0.0], vec![0.0], vec![0.0]));
    let zero = get(PrecursorContext {
        instrument_id: Some(0),
        ..Default::default()
    });
    assert_eq!(zero, unknown, "instrument id 0 must encode as unknown");
    let known = get(PrecursorContext {
        instrument_id: Some(3),
        charge: Some(2),
        ..Default::default()
    });
    assert_eq!(known, (vec![3.0], vec![1.0], vec![2.0], vec![1.0]));
}

#[test]
fn foundation_artifact_predicts_rt() {
    let Some(onnx) = std::env::var_os("ANDES_FOUNDATION_ONNX") else {
        eprintln!("skipped: set ANDES_FOUNDATION_ONNX to run the Foundation artifact test");
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let manifest = serde_json::json!({
        "id": "foundation-test",
        "onnx": std::path::Path::new(&onnx).canonicalize().unwrap(),
        "inputs": INPUTS.iter().map(|n| serde_json::json!({"name": n})).collect::<Vec<_>>(),
        "outputs": [{"name": "rt"}, {"name": "ccs"}, {"name": "ms2"}],
        "task": "retention_time",
        // student_compact_v3_seed20261006/metadata.yaml target_normalization
        "extras": {"target_normalization": {
            "rt": {"mean": 51.75197348460411, "std": 22.014160822645533},
            "ccs": {"mean": 458.4474824107793, "std": 105.58183846308388},
        }},
    });
    std::fs::write(dir.path().join(FOUNDATION_MANIFEST), manifest.to_string()).unwrap();
    let kind = match std::env::var("ANDES_FOUNDATION_BACKEND").as_deref() {
        Ok("ort") => BackendKind::Ort,
        _ => BackendKind::Tract,
    };
    let engine_of = || Engine {
        kind,
        opts: BackendOptions::default(),
    };
    let engine = Engine {
        kind,
        opts: BackendOptions::default(),
    };
    let p = Foundation::new(dir.path(), engine).expect("load Foundation");

    // Fixture case `unmodified_peptide` (redeem-artifacts/expected/expected.tsv):
    // PEPTIDE, charge 2, m/z 799.4, NCE 30, unknown instrument -> RT 40.587, CCS 370.899.
    let pep = form("K.PEPTIDE.A");
    let ctx = PrecursorContext {
        charge: Some(2),
        precursor_mz: Some(799.4),
        nce: Some(30.0),
        instrument_id: None,
    };
    let mut s0 = p.sessions().unwrap();
    let (rt, ccs) = p.rt_ccs(&mut s0[0], &[&pep], &[ctx]).unwrap();
    assert!((rt[0] - 40.586754).abs() < 1e-3, "RT {}", rt[0]);
    assert!((ccs[0] - 370.89905).abs() < 1e-3, "CCS {}", ccs[0]);

    // Fail closed without target normalization.
    let bare = tempfile::tempdir().unwrap();
    let mut m2 = manifest.clone();
    m2.as_object_mut().unwrap().remove("extras");
    std::fs::write(bare.path().join(FOUNDATION_MANIFEST), m2.to_string()).unwrap();
    let err = Foundation::new(bare.path(), engine_of())
        .err()
        .expect("must fail");
    assert!(err.to_string().contains("target_normalization"), "{err}");
    let mut s = p.sessions().unwrap();

    let forms = [
        form("K.LGGNEQVTR.Y"),
        form("K.M+15.99491EEHILR.P"),
        form("R.GAGSSEPVTGLDAK.T"),
    ];
    let refs: Vec<&Form> = forms.iter().collect();
    assert!(refs.iter().all(|f| p.supports_rt(f)));
    let batch = p.rt(&mut s, &refs).expect("batched RT");
    assert_eq!(batch.len(), 3);
    assert!(batch.iter().all(|v| v.is_finite()), "{batch:?}");
    for (f, b) in refs.iter().zip(&batch) {
        let one = p.rt(&mut s, &[f]).unwrap()[0];
        assert!(
            (one - b).abs() < 1e-3,
            "batch {b} vs single {one} for {}",
            f.seq
        );
    }
    let ctx = vec![PrecursorContext::default(); 3];
    let (rt, ccs) = p.rt_ccs(&mut s[0], &refs, &ctx).unwrap();
    assert_eq!(rt, batch);
    assert!(ccs.iter().all(|v| v.is_finite()), "{ccs:?}");
    let ms2p = Foundation::with(dir.path(), engine_of(), false, true, Some(30.0)).unwrap();
    let mut s2 = ms2p.sessions().unwrap();
    let items: Vec<(&Form, u8)> = refs.iter().map(|f| (*f, 2u8)).collect();
    let ms2 = ms2p.ms2(&mut s2, &items).expect("MS2");
    for ((f, _), v) in items.iter().zip(&ms2) {
        assert_eq!(v.len(), (f.seq.len() - 1) * 4, "{}", f.seq);
        assert!(v.iter().all(|x| x.is_finite()));
        assert!(v.iter().any(|x| *x > 0.0), "{}: all-zero MS2", f.seq);
    }
    eprintln!("Foundation MS2[0][..8]: {:?}", &ms2[0][..8]);
    eprintln!("Foundation RT: {batch:?}");
    eprintln!("Foundation CCS: {ccs:?}");

    // One Foundation pass per batch serves RT, MS2 and IM together.
    let all = Foundation::with(dir.path(), engine_of(), true, true, Some(30.0))
        .unwrap()
        .with_im(true);
    let mut sa = all.sessions().unwrap();
    let ms2_all = all.ms2(&mut sa, &items).unwrap();
    assert_eq!(all.forward_count(), 1);
    let im = all.im(&mut sa, &items).unwrap();
    let rt_all = all.rt(&mut sa, &refs).unwrap();
    assert_eq!(all.forward_count(), 2, "RT must retain its absent-charge context");
    assert_eq!(ms2_all, ms2, "MS2 changed by serving RT/IM");
    let baseline = Foundation::with(dir.path(), engine_of(), true, true, Some(30.0)).unwrap();
    let mut sb = baseline.sessions().unwrap();
    let rt_baseline = baseline.rt(&mut sb, &refs).unwrap();
    assert_eq!(rt_all, rt_baseline, "MS2 must not change absent-charge RT");
    assert!(
        im.iter().all(|v| v.is_finite() && *v > 0.4 && *v < 1.8),
        "{im:?}"
    );
    assert!(rt_all.iter().all(|v| v.is_finite()));
    eprintln!("Foundation 1/K0 at z=2: {im:?}");

    // IM alone still takes one pass per batch, and RT then reuses it.
    let only = Foundation::with(dir.path(), engine_of(), true, false, Some(30.0))
        .unwrap()
        .with_im(true);
    let mut so = only.sessions().unwrap();
    let im_only = only.im(&mut so, &items).unwrap();
    only.rt(&mut so, &refs).unwrap();
    // RT intentionally uses a second pass with charge absent, so IM + RT is two forwards.
    assert_eq!(only.forward_count(), 2);
    // Mixed-length batch parity: the forms above intentionally span different sequence lengths.
    let mixed_batch = only.rt(&mut so, &refs).unwrap();
    for (i, f) in refs.iter().enumerate() {
        assert!((mixed_batch[i] - only.rt(&mut so, &[*f]).unwrap()[0]).abs() < 1e-3);
    }
    assert_eq!(im_only, im);

    // The fixture's CCS through the alphabase conversion.
    let pctx = PrecursorContext {
        charge: Some(2),
        precursor_mz: Some(799.4),
        nce: Some(30.0),
        instrument_id: None,
    };
    let (_, c) = p.rt_ccs(&mut s0[0], &[&pep], &[pctx]).unwrap();
    let k0 = onnx_infer::predictors::ccs_to_mobility_bruker(f64::from(c[0]), 2, 799.4);
    assert!((k0 - 0.918086).abs() < 1e-5, "1/K0 {k0}");
}
