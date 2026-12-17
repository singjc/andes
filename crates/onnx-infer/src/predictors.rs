pub mod calibration;
pub mod form;
pub mod spectral;

use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};

use serde::Deserialize;

use crate::deeplc::{self, DeepLcPeptide};
use crate::error::{Error, Result};
use crate::ms2::{Ms2Conditions, Ms2Model, Ms2Scratch, N_BASE_ION, N_ION};
use crate::peptdeep::{pack_ms2_batch, pack_rt_batch, PeptDeepPeptide};
use crate::rt::{RtModel, Scratch};
use crate::{BackendKind, BackendOptions, OnnxSession};

use form::{Form, Mod};
use spectral::Ion;

#[derive(Clone, Debug)]
pub struct Engine {
    pub kind: BackendKind,
    pub opts: BackendOptions,
}

impl Engine {
    pub fn load(&self, dir: &Path, manifest: &str) -> Result<OnnxSession> {
        let path = dir.join(manifest);
        if !path.is_file() {
            return Err(Error::InvalidArg(format!(
                "model manifest {} not found",
                path.display()
            )));
        }
        OnnxSession::from_manifest_with(&path, self.kind, &self.opts)
            .map_err(|e| Error::InvalidArg(format!("loading {}: {e}", path.display())))
    }
}

pub trait Predictor: Sync {
    fn prefix(&self) -> &str;
    fn ions(&self) -> &[Ion];
    fn has_rt(&self) -> bool;
    fn supports_rt(&self, form: &Form) -> bool;
    fn supports_ms2(&self, form: &Form, charge: u8) -> bool;
    fn batch_key(&self, form: &Form) -> usize;
    fn sessions(&self) -> Result<Vec<OnnxSession>>;
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>>;
    fn ms2(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>>;
    /// Whether the predictor serves precursor ion mobility ([`Predictor::im`]).
    fn has_im(&self) -> bool {
        false
    }
    /// Predicted inverse reduced ion mobility 1/K0 (V·s/cm²) of each (form, charge); NaN where
    /// the predictor has none.
    fn im(&self, _s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<f32>> {
        Ok(vec![f32::NAN; items.len()])
    }
}

/// Mason-Schamp coefficient of alphabase for Bruker timsTOF: `CCS_IM_COEF: 1059.62245` in
/// alphabase 1.9.0 `constants/const_files/common_constants.yaml` (MOBILITY), "the estimated
/// constant coef in Mason Schamp equation of Bruker"; it folds in the drift gas temperature
/// (305 K) and unit factors.
pub const CCS_IM_COEF: f64 = 1059.62245;
/// Drift gas mass (Da) of the same alphabase table: `IM_GAS_MASS: 28.0`, N2. alphabase uses 28.0,
/// not the exact 28.0134, and so does this, to reproduce its mobilities.
pub const IM_GAS_MASS: f64 = 28.0;

/// CCS (Å²) to 1/K0 (V·s/cm²) as alphabase `peptide.mobility.ccs_to_mobility_bruker`:
/// `ccs * sqrt(reduced_mass) / charge / CCS_IM_COEF` with
/// `reduced_mass = mz * z * IM_GAS_MASS / (mz * z + IM_GAS_MASS)`. NaN for a charge of 0.
pub fn ccs_to_mobility_bruker(ccs: f64, charge: u8, precursor_mz: f64) -> f64 {
    if charge == 0 {
        return f64::NAN;
    }
    let z = f64::from(charge);
    let m = precursor_mz * z;
    let reduced = m * IM_GAS_MASS / (m + IM_GAS_MASS);
    ccs * reduced.sqrt() / z / CCS_IM_COEF
}

pub struct FoundationOnnx {
    session: std::sync::Mutex<OnnxSession>,
    input_names: Vec<String>,
    rt_output: String,
    ccs_output: String,
    ms2_output: String,
}

impl FoundationOnnx {
    pub fn load(dir: &Path, manifest: &str, engine: Engine) -> Result<Self> {
        let session = engine.load(dir, manifest)?;
        let model = session.manifest().ok_or_else(|| {
            Error::Inference("Foundation model must be loaded from a manifest".into())
        })?;
        let extras = &model.extras;
        let name = |key: &str, default: &str| {
            extras
                .get(key)
                .and_then(serde_json::Value::as_str)
                .unwrap_or(default)
                .to_string()
        };
        let rt_output = name("rt_output", "rt");
        let ccs_output = name("ccs_output", "ccs");
        let ms2_output = name("ms2_output", "ms2");
        let input_names: Vec<String> = model.inputs.iter().map(|spec| spec.name.clone()).collect();
        if input_names.is_empty() {
            return Err(Error::ManifestInvalid(
                "Foundation manifest must declare inputs".into(),
            ));
        }
        for input in &input_names {
            if !session.input_names().iter().any(|name| name == input) {
                return Err(Error::ManifestInvalid(format!(
                    "Foundation input `{input}` is not present in the model"
                )));
            }
        }
        for output in [&rt_output, &ccs_output, &ms2_output] {
            if !session.output_names().iter().any(|name| name == output) {
                return Err(Error::ManifestInvalid(format!(
                    "Foundation output `{output}` is not present in the model"
                )));
            }
        }
        Ok(Self {
            session: std::sync::Mutex::new(session),
            input_names,
            rt_output,
            ccs_output,
            ms2_output,
        })
    }

    fn output(outputs: &[crate::NamedTensor], name: &str) -> Result<Vec<f32>> {
        outputs
            .iter()
            .find(|output| output.name == name)
            .map(|output| output.data.clone())
            .ok_or_else(|| Error::Inference(format!("Foundation model did not produce `{name}`")))
    }

    pub fn predict_batch(&self, batch: &FoundationBatch) -> Result<FoundationPrediction> {
        <Self as FoundationPredictor>::predict(self, FoundationInput { batch })
    }

    pub fn predict_form<F>(&self, form: &Form, featurizer: &F) -> Result<FoundationPrediction>
    where
        F: FoundationFeaturizer + ?Sized,
    {
        let batch = featurizer.featurize(form)?;
        self.predict_batch(&batch)
    }
}

impl FoundationPredictor for FoundationOnnx {
    fn predict(&self, input: FoundationInput<'_>) -> Result<FoundationPrediction> {
        let supplied: std::collections::HashSet<&str> = input
            .batch
            .inputs
            .iter()
            .map(|tensor| tensor.name.as_str())
            .collect();
        for name in &self.input_names {
            if !supplied.contains(name.as_str()) {
                return Err(Error::InvalidArg(format!(
                    "Foundation batch is missing model input `{name}`"
                )));
            }
        }
        if let Some(extra) = input
            .batch
            .inputs
            .iter()
            .find(|tensor| !self.input_names.contains(&tensor.name))
        {
            return Err(Error::InvalidArg(format!(
                "Foundation batch has unexpected input `{}`",
                extra.name
            )));
        }
        let mut session = self
            .session
            .lock()
            .map_err(|_| Error::Inference("Foundation session lock poisoned".into()))?;
        let outputs = session.run(&input.batch.inputs)?;
        let rt = Self::output(&outputs, &self.rt_output)?;
        let ccs = Self::output(&outputs, &self.ccs_output)?;
        let ms2 = Self::output(&outputs, &self.ms2_output)?;
        let rt = *rt
            .first()
            .ok_or_else(|| Error::Inference("Foundation RT output is empty".into()))?;
        let ccs = *ccs
            .first()
            .ok_or_else(|| Error::Inference("Foundation CCS output is empty".into()))?;
        Ok(FoundationPrediction { rt, ccs, ms2 })
    }
}

/// Input passed to a shared Foundation forward model.
#[derive(Clone, Copy, Debug)]
pub struct FoundationInput<'a> {
    pub batch: &'a FoundationBatch,
}

/// Named tensors prepared by the native Foundation featurizer.
#[derive(Clone, Debug, Default)]
pub struct FoundationBatch {
    pub inputs: Vec<crate::NamedTensor>,
}

pub trait FoundationFeaturizer: Sync {
    fn featurize(&self, form: &Form) -> Result<FoundationBatch>;
}

/// The canonical Foundation featurizer (`redeem-foundation-featurizer`) over andes [`Form`]s.
///
/// Integer inputs (`residue_ids`, `instrument_ids`) are carried as exact `f32` values and cast
/// by the backend to the model's declared type (ONNX `UINT32` for the Foundation artifacts).
pub struct RedeemFoundationFeaturizer {
    inner: redeem_foundation_featurizer::PeptideGraphFeaturizer,
}

impl RedeemFoundationFeaturizer {
    pub fn new(config: redeem_foundation_featurizer::FoundationFeaturizerConfig) -> Result<Self> {
        config.validate().map_err(Error::InvalidArg)?;
        let inner = redeem_foundation_featurizer::PeptideGraphFeaturizer::new(config)
            .map_err(|e| Error::InvalidArg(format!("Foundation featurizer: {e}")))?;
        Ok(Self { inner })
    }

    /// The featurizer input of `form`: site 0 is the N-terminus, site k residue k.
    pub fn peptidoform(form: &Form) -> redeem_foundation_featurizer::PeptidoformInput {
        use redeem_foundation_featurizer::{FoundationModification, FoundationModificationSite};
        let modifications = form
            .mods
            .iter()
            .map(|&(site, m)| {
                let (scope, index) = if site == 0 {
                    (FoundationModificationSite::NTerm, 0)
                } else {
                    (FoundationModificationSite::Residue(site - 1), site - 1)
                };
                FoundationModification::unimod(scope, index, m.unimod(), m.mono() as f32)
            })
            .collect();
        redeem_foundation_featurizer::PeptidoformInput {
            sequence: form.seq.clone(),
            modifications,
        }
    }

    pub fn featurize_forms(&self, forms: &[&Form]) -> Result<FoundationBatch> {
        self.featurize_with_context(forms, &vec![PrecursorContext::default(); forms.len()])
    }

    /// Featurizes `forms` with one precursor context each, encoded as in Redeem training.
    pub fn featurize_with_context(
        &self,
        forms: &[&Form],
        contexts: &[PrecursorContext],
    ) -> Result<FoundationBatch> {
        let peptides: Vec<_> = forms.iter().map(|f| Self::peptidoform(f)).collect();
        let err = |e: redeem_foundation_featurizer::FeaturizerError| {
            Error::InvalidArg(format!("Foundation featurizer: {e}"))
        };
        let mut d = self.inner.featurize_data(&peptides).map_err(err)?;
        d.set_context(contexts).map_err(err)?;
        let (b, l, a, f) = (
            d.batch_size,
            d.max_sequence_len,
            d.max_atoms_per_residue,
            d.atom_feature_dim,
        );
        let ids = |v: Vec<u32>| v.into_iter().map(|x| x as f32).collect::<Vec<_>>();
        let t = crate::NamedTensor::new;
        Ok(FoundationBatch {
            inputs: vec![
                t("atom_features", vec![b, l, a, f], d.atom_features)?,
                t("adjacency", vec![b, l, a, a], d.adjacency)?,
                t("atom_mask", vec![b, l, a], d.atom_mask)?,
                t("residue_ids", vec![b, l], ids(d.residue_ids))?,
                t("residue_mask", vec![b, l], d.residue_mask)?,
                t("charge", vec![b], d.charge)?,
                t("charge_present", vec![b], d.charge_present)?,
                t("precursor_mz", vec![b], d.precursor_mz)?,
                t("precursor_mz_present", vec![b], d.precursor_mz_present)?,
                t("nce", vec![b], d.nce)?,
                t("nce_present", vec![b], d.nce_present)?,
                t("instrument_ids", vec![b], ids(d.instrument_ids))?,
                t("instrument_present", vec![b], d.instrument_present)?,
            ],
        })
    }
}

impl FoundationFeaturizer for RedeemFoundationFeaturizer {
    fn featurize(&self, form: &Form) -> Result<FoundationBatch> {
        self.featurize_forms(&[form])
    }
}

pub use redeem_foundation_featurizer::PrecursorContext;

/// Manifest file name of the Foundation model in `--predictor-models`.
pub const FOUNDATION_MANIFEST: &str = "foundation.json";

/// Manifest written by the redeem Foundation exporter, read when [`FOUNDATION_MANIFEST`] is absent.
pub const REDEEM_FOUNDATION_MANIFEST: &str = "manifest.json";

/// Load the Foundation session from `foundation.json`, or else from the redeem exporter's
/// `manifest.json`, so a released artifact directory works without conversion.
fn load_foundation_session(engine: &Engine, dir: &Path) -> Result<OnnxSession> {
    let redeem = dir.join(REDEEM_FOUNDATION_MANIFEST);
    if dir.join(FOUNDATION_MANIFEST).is_file() || !redeem.is_file() {
        return engine.load(dir, FOUNDATION_MANIFEST);
    }
    let manifest = crate::ModelManifest::from_redeem_foundation(&redeem)?;
    OnnxSession::from_model_manifest_with(manifest, engine.kind, &engine.opts)
        .map_err(|e| Error::InvalidArg(format!("loading {}: {e}", redeem.display())))
}

/// The Foundation model as an RT [`Predictor`]: featurized natively, run through ONNX.
pub struct Foundation {
    dir: PathBuf,
    engine: Engine,
    featurizer_config: redeem_foundation_featurizer::FoundationFeaturizerConfig,
    rt_output: String,
    ccs_output: String,
    ms2_output: String,
    /// Channels per cleavage of the MS2 output; the first four are b1, b2, y1, y2.
    ms2_channels: usize,
    max_len: usize,
    dynamic_len: bool,
    load_rt: bool,
    load_ms2: bool,
    load_im: bool,
    nce: Option<f32>,
    instrument_id: Option<u32>,
    /// `(mean, std)` of the RT and CCS training targets: value = normalized * std + mean.
    rt_norm: (f32, f32),
    ccs_norm: (f32, f32),
    /// CCS (Å², denormalized) of every (form, charge) forwarded with its charge context, when
    /// IM is served: [`Predictor::im`] reads it, so the MS2 pass also serves IM.
    ccs_seen: std::sync::Mutex<HashMap<(Form, u8), f32>>,
    /// Forward passes run; the single-pass tests read it.
    forwards: std::sync::atomic::AtomicUsize,
}

/// `(mean, std)` of `target_normalization.<key>` in the Foundation manifest extras.
fn target_norm(
    extras: &std::collections::BTreeMap<String, serde_json::Value>,
    key: &str,
) -> Result<(f32, f32)> {
    let t = extras.get("target_normalization").and_then(|t| t.get(key));
    let get = |f: &str| t.and_then(|t| t.get(f)).and_then(serde_json::Value::as_f64);
    match (get("mean"), get("std")) {
        (Some(m), Some(s)) if m.is_finite() && s.is_finite() && s > 0.0 => Ok((m as f32, s as f32)),
        _ => Err(Error::ManifestInvalid(format!(
            "Foundation manifest needs target_normalization.{key}.mean and .std (std > 0) \
             from the checkpoint metadata"
        ))),
    }
}

/// The Foundation MS2 head channels andes scores: b1, b2, y1, y2 of each cleavage, the first
/// four channels of the head (then b-H2O, y-H2O, b-NH3, y-NH3, which andes does not use).
/// Cleavage i holds b(i+1) and y(n-1-i), the same site-major layout as [`MS2_IONS`].
const FOUNDATION_IONS: [Ion; 4] = MS2_IONS;

impl Foundation {
    /// RT only, without precursor context.
    pub fn new(dir: &Path, engine: Engine) -> Result<Self> {
        Self::with(dir, engine, true, false, None)
    }

    /// `load_rt`/`load_ms2` choose the predictions served; `nce` is the run's collision energy
    /// (unknown when `None`).
    pub fn with(
        dir: &Path,
        engine: Engine,
        load_rt: bool,
        load_ms2: bool,
        nce: Option<f32>,
    ) -> Result<Self> {
        let session = load_foundation_session(&engine, dir)
            .map_err(|e| match engine.kind {
                BackendKind::Tract => Error::InvalidArg(format!(
                "{e}. The Foundation model needs ONNX Runtime: tract cannot optimize its graph \
                 (PushSliceUp, tract 0.21 and 0.22); use --predictor-backend ort with a build \
                 that has --features ort"
            )),
                _ => e,
            })?;
        let extras = &session
            .manifest()
            .ok_or_else(|| {
                Error::Inference("Foundation model must be loaded from a manifest".into())
            })?
            .extras;
        let num = |k: &str, d: usize| {
            extras
                .get(k)
                .and_then(serde_json::Value::as_u64)
                .map_or(d, |v| v as usize)
        };
        let def = redeem_foundation_featurizer::FoundationFeaturizerConfig::default();
        let config = redeem_foundation_featurizer::FoundationFeaturizerConfig {
            max_sequence_len: num("sequence_length", def.max_sequence_len),
            max_atoms_per_residue: num("atoms_per_residue", def.max_atoms_per_residue),
            atom_feature_dim: num("atom_feature_dim", def.atom_feature_dim),
        };
        let rt_output = extras
            .get("rt_output")
            .and_then(serde_json::Value::as_str)
            .unwrap_or("rt")
            .to_string();
        let ccs_output = extras
            .get("ccs_output")
            .and_then(serde_json::Value::as_str)
            .unwrap_or("ccs")
            .to_string();
        let ms2_output = extras
            .get("ms2_output")
            .and_then(serde_json::Value::as_str)
            .unwrap_or("ms2")
            .to_string();
        let ms2_channels = num("ms2_channels", 8);
        let rt_norm = target_norm(extras, "rt")?;
        let ccs_norm = target_norm(extras, "ccs")?;
        if load_ms2 && ms2_channels < FOUNDATION_IONS.len() {
            return Err(Error::ManifestInvalid(format!(
                "Foundation ms2_channels {ms2_channels} < 4 (b1, b2, y1, y2)"
            )));
        }
        for out in [&rt_output, &ccs_output, &ms2_output] {
            if !session.output_names().iter().any(|n| n == out) {
                return Err(Error::ManifestInvalid(format!(
                    "Foundation output `{out}` is not present in the model"
                )));
            }
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            engine,
            featurizer_config: config.clone(),
            rt_output,
            ccs_output,
            ms2_output,
            ms2_channels,
            load_rt,
            load_ms2,
            load_im: false,
            nce,
            instrument_id: None,
            rt_norm,
            ccs_norm,
            ccs_seen: Default::default(),
            forwards: Default::default(),
            max_len: config.max_sequence_len,
            dynamic_len: extras
                .get("dynamic_sequence_length")
                .and_then(serde_json::Value::as_bool)
                .unwrap_or(false),
        })
    }

    /// Map an optional acquisition-context key through `instrument_contexts.tsv`.
    ///
    /// Same resolution as OpenMS `resolveFoundationInstrumentContext`: exact key, then strip
    /// trailing `|faims` / `|ms2=...` segments one at a time, then `unknown|<activation>`, then
    /// `unknown`. An id of 0 means unknown and is sent as absent.
    pub fn with_instrument_key(mut self, key: &str) -> Result<Self> {
        let path = self.dir.join("instrument_contexts.tsv");
        let text = std::fs::read_to_string(&path)
            .map_err(|e| Error::InvalidArg(format!("reading {}: {e}", path.display())))?;
        let entries = parse_instrument_contexts(&text);
        self.instrument_id = resolve_instrument_context(&entries, key).filter(|&id| id != 0);
        Ok(self)
    }

    /// Numeric id selected by the optional context key. Zero means absent or unknown.
    pub fn instrument_id(&self) -> u32 { self.instrument_id.unwrap_or(0) }

    /// Also serve precursor ion mobility (1/K0 from the CCS head) from the same forward passes.
    pub fn with_im(mut self, on: bool) -> Self {
        self.load_im = on;
        self
    }

    /// Forward passes run so far.
    pub fn forward_count(&self) -> usize {
        self.forwards.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// RT (minutes) and CCS (Å²) of `forms`, one context each, from one forward pass,
    /// denormalized with the manifest's `target_normalization`.
    pub fn rt_ccs(
        &self,
        s: &mut OnnxSession,
        forms: &[&Form],
        contexts: &[PrecursorContext],
    ) -> Result<(Vec<f32>, Vec<f32>)> {
        if forms.is_empty() {
            return Ok((Vec::new(), Vec::new()));
        }
        let (rt, ccs, _, _) = self.forward(s, forms, contexts, false)?;
        if rt.len() != forms.len() || ccs.len() != forms.len() {
            return Err(Error::Inference(format!(
                "Foundation output has {} RT / {} CCS values for {} peptides",
                rt.len(),
                ccs.len(),
                forms.len()
            )));
        }
        let de = |v: Vec<f32>, (m, s): (f32, f32)| v.into_iter().map(|x| x * s + m).collect();
        Ok((de(rt, self.rt_norm), de(ccs, self.ccs_norm)))
    }

    /// Normalized RT, CCS and (when `ms2`) MS2 outputs of one forward pass.
    fn forward(
        &self,
        s: &mut OnnxSession,
        forms: &[&Form],
        contexts: &[PrecursorContext],
        ms2: bool,
    ) -> Result<(Vec<f32>, Vec<f32>, Vec<f32>, usize)> {
        let featurizer = if self.dynamic_len {
            let width = forms.iter().map(|f| f.seq.len()).max().unwrap_or(2).max(2);
            if width > self.max_len {
                return Err(Error::InvalidArg(format!(
                    "Foundation batch length {width} exceeds max {}",
                    self.max_len
                )));
            }
            let mut config = self.featurizer_config.clone();
            config.max_sequence_len = width;
            RedeemFoundationFeaturizer::new(config)?
        } else {
            RedeemFoundationFeaturizer::new(self.featurizer_config.clone())?
        };
        let batch = featurizer.featurize_with_context(forms, contexts)?;
        self.forwards
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let out = s.run(&batch.inputs)?;
        let rt = FoundationOnnx::output(&out, &self.rt_output)?;
        let ccs = FoundationOnnx::output(&out, &self.ccs_output)?;
        let m = if ms2 {
            FoundationOnnx::output(&out, &self.ms2_output)?
        } else {
            Vec::new()
        };
        let ms2_tensor_rows = if ms2 {
            out.iter()
                .find(|tensor| tensor.name == self.ms2_output)
                .and_then(|tensor| tensor.shape.get(1).copied())
                .ok_or_else(|| Error::Inference("Foundation MS2 output has no cleavage dimension".into()))?
        } else {
            0
        };
        Ok((rt, ccs, m, ms2_tensor_rows))
    }

    /// Monoisotopic precursor m/z of `f` at charge `z`.
    pub fn precursor_mz(f: &Form, z: u8) -> Option<f32> {
        let res: f64 = f.seq.chars().map(form::residue_mass).sum::<Option<f64>>()?;
        let mods: f64 = f.mods.iter().map(|(_, m)| m.mono()).sum();
        let z = f64::from(z.max(1));
        Some(((res + mods + form::H2O + z * form::PROTON) / z) as f32)
    }

    /// One forward pass of `items` with their charge context; caches the CCS (per form and
    /// charge) it gives for [`Predictor::im`], and returns the MS2 output when `ms2`. RT is
    /// deliberately not cached here because [`Predictor::rt`] has an absent-charge contract.
    fn charged_pass(
        &self,
        s: &mut OnnxSession,
        items: &[(&Form, u8)],
        ms2: bool,
    ) -> Result<(Vec<f32>, usize)> {
        let forms: Vec<&Form> = items.iter().map(|(f, _)| *f).collect();
        let ctx: Vec<PrecursorContext> = items
            .iter()
            .map(|&(f, z)| PrecursorContext {
                charge: Some(i32::from(z)),
                precursor_mz: Self::precursor_mz(f, z),
                nce: self.nce,
                instrument_id: self.instrument_id,
            })
            .collect();
        let (_rt, ccs, out, rows) = self.forward(s, &forms, &ctx, ms2)?;
        if self.load_im && ccs.len() == items.len() {
            let (m, sd) = self.ccs_norm;
            let mut seen = self.ccs_seen.lock().expect("Foundation CCS cache");
            for (&(f, z), c) in items.iter().zip(ccs) {
                seen.entry((f.clone(), z)).or_insert(c * sd + m);
            }
        }
        Ok((out, rows))
    }

    fn encodable(&self, f: &Form) -> bool {
        !f.seq.is_empty()
            && f.seq.len() <= self.max_len
            && f.seq
                .chars()
                .all(|c| redeem_foundation_featurizer::residue_token_id(c) != 0)
    }
}

impl Predictor for Foundation {
    fn prefix(&self) -> &str {
        "foundation"
    }
    fn ions(&self) -> &[Ion] {
        if self.load_ms2 {
            &FOUNDATION_IONS
        } else {
            &[]
        }
    }
    fn has_rt(&self) -> bool {
        self.load_rt
    }
    fn supports_rt(&self, f: &Form) -> bool {
        self.load_rt && self.encodable(f)
    }
    fn supports_ms2(&self, f: &Form, z: u8) -> bool {
        self.load_ms2 && z > 0 && f.seq.len() >= 2 && self.encodable(f)
    }
    fn batch_key(&self, f: &Form) -> usize {
        if self.dynamic_len {
            f.seq.len()
        } else {
            0
        }
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(vec![load_foundation_session(&self.engine, &self.dir)?])
    }
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let ctx = vec![PrecursorContext::default(); forms.len()];
        Ok(self.rt_ccs(&mut s[0], forms, &ctx)?.0)
    }
    fn has_im(&self) -> bool {
        self.load_im
    }
    fn im(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<f32>> {
        let todo: Vec<(&Form, u8)> = {
            let seen = self.ccs_seen.lock().expect("Foundation CCS cache");
            let mut t: Vec<(&Form, u8)> = items
                .iter()
                .copied()
                .filter(|&(f, z)| {
                    self.load_im
                        && z > 0
                        && self.encodable(f)
                        && !seen.contains_key(&(f.clone(), z))
                })
                .collect();
            let mut once = std::collections::HashSet::new();
            t.retain(|p| once.insert(*p));
            t
        };
        if !todo.is_empty() {
            self.charged_pass(&mut s[0], &todo, false)?;
        }
        let seen = self.ccs_seen.lock().expect("Foundation CCS cache");
        Ok(items
            .iter()
            .map(|&(f, z)| {
                let ccs = seen.get(&(f.clone(), z)).copied();
                match (ccs, Self::precursor_mz(f, z)) {
                    (Some(c), Some(mz)) => {
                        ccs_to_mobility_bruker(f64::from(c), z, f64::from(mz)) as f32
                    }
                    _ => f32::NAN,
                }
            })
            .collect())
    }
    fn ms2(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        if items.is_empty() {
            return Ok(Vec::new());
        }
        let (ms2, rows) = self.charged_pass(&mut s[0], items, true)?;
        let c = self.ms2_channels;
        if ms2.len() != items.len() * rows * c {
            return Err(Error::Inference(format!(
                "Foundation MS2 output has {} values, expected {} x {rows} x {c}",
                ms2.len(),
                items.len()
            )));
        }
        Ok(items
            .iter()
            .enumerate()
            .map(|(i, (f, _))| {
                let block = &ms2[i * rows * c..(i + 1) * rows * c];
                (0..f.seq.len() - 1)
                    .flat_map(|k| block[k * c..k * c + FOUNDATION_IONS.len()].iter().copied())
                    .collect()
            })
            .collect())
    }
}

/// `key -> id` from `instrument_contexts.tsv` (`instrument_id<TAB>key`, header optional).
pub fn parse_instrument_contexts(text: &str) -> HashMap<String, u32> {
    text.lines()
        .filter_map(|line| {
            let (id, key) = line.split_once('\t')?;
            Some((key.trim().to_owned(), id.parse::<u32>().ok()?))
        })
        .collect()
}

/// Resolve an acquisition-context key like OpenMS `resolveFoundationInstrumentContext`: exact,
/// then drop trailing `|faims` and `|ms2=...` segments one at a time, then
/// `unknown|<activation>`, then `unknown`. `None` only for an empty key or a table without
/// `unknown`.
pub fn resolve_instrument_context(entries: &HashMap<String, u32>, key: &str) -> Option<u32> {
    if key.is_empty() {
        return None;
    }
    if let Some(&id) = entries.get(key) {
        return Some(id);
    }
    let mut candidate = key;
    while let Some((head, tail)) = candidate.rsplit_once('|') {
        if tail != "faims" && !tail.starts_with("ms2=") {
            break;
        }
        candidate = head;
        if let Some(&id) = entries.get(candidate) {
            return Some(id);
        }
    }
    if let Some((_, activation)) = candidate.rsplit_once('|') {
        if let Some(&id) = entries.get(&format!("unknown|{activation}")) {
            return Some(id);
        }
    }
    entries.get("unknown").copied()
}

pub fn predict_form(
    predictor: &dyn FoundationPredictor,
    form: &Form,
    featurizer: &dyn FoundationFeaturizer,
) -> Result<FoundationPrediction> {
    let batch = featurizer.featurize(form)?;
    predictor.predict(FoundationInput { batch: &batch })
}

/// Outputs produced together by a shared Foundation forward model.
#[derive(Clone, Debug, PartialEq)]
pub struct FoundationPrediction {
    pub rt: f32,
    pub ccs: f32,
    pub ms2: Vec<f32>,
}

/// Version-neutral boundary for a model that predicts RT, CCS, and MS2 together.
///
/// Implementations may be backed by any inference engine. This interface deliberately does not
/// prescribe model files, tensor names, or an ONNX execution strategy.
pub trait FoundationPredictor: Sync {
    fn predict(&self, input: FoundationInput<'_>) -> Result<FoundationPrediction>;
}

pub struct NativeRt {
    model: RtModel,
}

impl NativeRt {
    pub fn from_bytes(buf: &[u8]) -> Result<Self> {
        let model = RtModel::from_bytes(buf)
            .map_err(|e| Error::InvalidArg(format!("andes-rt weights: {e}")))?;
        Ok(Self { model })
    }

    pub fn load(path: &Path) -> Result<Self> {
        let model = RtModel::load(path)
            .map_err(|e| Error::InvalidArg(format!("andes-rt weights {}: {e}", path.display())))?;
        Ok(Self { model })
    }
}

impl Predictor for NativeRt {
    fn prefix(&self) -> &str {
        "andesrt"
    }
    fn ions(&self) -> &[Ion] {
        &[]
    }
    fn has_rt(&self) -> bool {
        true
    }
    fn supports_rt(&self, f: &Form) -> bool {
        f.rt_peptide().encode().is_some()
    }
    fn supports_ms2(&self, _: &Form, _: u8) -> bool {
        false
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(Vec::new())
    }
    fn rt(&self, _: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let mut scratch = Scratch::default();
        Ok(forms
            .iter()
            .map(|f| {
                self.model
                    .predict_with(&f.rt_peptide(), &mut scratch)
                    .unwrap_or(f32::NAN)
            })
            .collect())
    }
    fn ms2(&self, _: &mut [OnnxSession], _: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        Err(Error::InvalidArg("andes-rt has no MS2 model".into()))
    }
}

const MS2_IONS: [Ion; 4] = [(true, 1), (true, 2), (false, 1), (false, 2)];

pub struct NativeMs2 {
    model: Ms2Model,
    /// The run's conditions at charge 0; [`Self::conditions`] sets the charge.
    run: Ms2Conditions,
}

impl NativeMs2 {
    pub fn from_bytes(
        buf: &[u8],
        nce: Option<f32>,
        activation: &str,
        instrument: &str,
    ) -> Result<Self> {
        let model = Ms2Model::from_bytes(buf)
            .map_err(|e| Error::InvalidArg(format!("andes-ms2 weights: {e}")))?;
        Ok(Self {
            model,
            run: Ms2Conditions::new(0, nce, activation, instrument),
        })
    }

    fn conditions(&self, charge: u8) -> Ms2Conditions {
        Ms2Conditions { charge, ..self.run }
    }
}

impl Predictor for NativeMs2 {
    fn prefix(&self) -> &str {
        "andesms2"
    }
    fn ions(&self) -> &[Ion] {
        &MS2_IONS
    }
    fn has_rt(&self) -> bool {
        false
    }
    fn supports_rt(&self, _: &Form) -> bool {
        false
    }
    fn supports_ms2(&self, f: &Form, z: u8) -> bool {
        z > 0 && f.seq.len() >= 2 && f.rt_peptide().encode().is_some()
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(Vec::new())
    }
    fn rt(&self, _: &mut [OnnxSession], _: &[&Form]) -> Result<Vec<f32>> {
        Err(Error::InvalidArg("andes-ms2 has no RT model".into()))
    }
    fn ms2(&self, _: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        let mut scratch = Ms2Scratch::default();
        items
            .iter()
            .map(|(f, z)| {
                let full = self
                    .model
                    .predict_with(&f.rt_peptide(), &self.conditions(*z), &mut scratch)
                    .ok_or_else(|| {
                        Error::Inference("andes-ms2 could not encode a peptidoform".into())
                    })?;
                let mut base = Vec::with_capacity(full.len() / N_ION * N_BASE_ION);
                for site in full.chunks_exact(N_ION) {
                    base.extend_from_slice(&site[..N_BASE_ION]);
                }
                Ok(base)
            })
            .collect()
    }
}

#[derive(Deserialize)]
pub struct PeptDeepMeta {
    pub mod_dim: usize,
    pub mods: HashMap<String, Vec<f32>>,
    pub ms2_frag_types: Vec<String>,
    pub instrument_index: HashMap<String, i64>,
    pub unknown_instrument_index: i64,
}

pub const PEPTDEEP_FILES: [&str; 3] = [
    "peptdeep_rt_dynamic.json",
    "peptdeep_ms2_dynamic.json",
    "peptdeep_mods.json",
];

pub struct PeptDeep {
    dir: PathBuf,
    meta: PeptDeepMeta,
    nce: f32,
    instrument: i64,
    cols: [usize; 4],
    engine: Engine,
    load_rt: bool,
    load_ms2: bool,
}

const PDEEP_IONS: [Ion; 4] = [(true, 1), (true, 2), (false, 1), (false, 2)];

impl PeptDeep {
    pub fn new(
        dir: &Path,
        nce: f32,
        instrument: &str,
        engine: Engine,
        load_rt: bool,
        load_ms2: bool,
    ) -> Result<Self> {
        let need = [
            (load_rt, PEPTDEEP_FILES[0]),
            (load_ms2, PEPTDEEP_FILES[1]),
            (true, PEPTDEEP_FILES[2]),
        ];
        for (want, name) in need {
            if want && !dir.join(name).is_file() {
                return Err(Error::InvalidArg(format!(
                    "PeptDeep model file {} not found",
                    dir.join(name).display()
                )));
            }
        }
        let meta_path = dir.join(PEPTDEEP_FILES[2]);
        let file = File::open(&meta_path)
            .map_err(|e| Error::InvalidArg(format!("{}: {e}", meta_path.display())))?;
        let meta: PeptDeepMeta = serde_json::from_reader(std::io::BufReader::new(file))
            .map_err(|e| Error::InvalidArg(format!("{}: {e}", meta_path.display())))?;
        let col = |n: &str| {
            meta.ms2_frag_types
                .iter()
                .position(|f| f == n)
                .ok_or_else(|| {
                    Error::InvalidArg(format!(
                        "{}: ms2_frag_types has no {n}",
                        meta_path.display()
                    ))
                })
        };
        let cols = [col("b_z1")?, col("b_z2")?, col("y_z1")?, col("y_z2")?];
        let instrument = *meta
            .instrument_index
            .get(&instrument.to_uppercase())
            .unwrap_or(&meta.unknown_instrument_index);
        Ok(Self {
            dir: dir.to_path_buf(),
            meta,
            nce,
            instrument,
            cols,
            engine,
            load_rt,
            load_ms2,
        })
    }

    pub fn known_mods(&self) -> impl Iterator<Item = &str> {
        self.meta.mods.keys().map(String::as_str)
    }

    pub fn ms2_frag_types(&self) -> &[String] {
        &self.meta.ms2_frag_types
    }

    pub fn ms2_columns(&self) -> [usize; 4] {
        self.cols
    }

    fn supported(&self, f: &Form) -> bool {
        f.mods
            .iter()
            .all(|(s, m)| self.meta.mods.contains_key(&m.alphabase(*s, f.residue(*s))))
    }

    fn peptides<'f>(
        &'f self,
        forms: &[&'f Form],
        names: &'f [Vec<String>],
    ) -> Vec<PeptDeepPeptide<'f>> {
        forms
            .iter()
            .zip(names)
            .map(|(f, n)| PeptDeepPeptide {
                sequence: &f.seq,
                mods: f
                    .mods
                    .iter()
                    .zip(n)
                    .map(|((s, _), name)| (*s, self.meta.mods[name].as_slice()))
                    .collect(),
            })
            .collect()
    }

    fn names(forms: &[&Form]) -> Vec<Vec<String>> {
        forms
            .iter()
            .map(|f| {
                f.mods
                    .iter()
                    .map(|(s, m)| m.alphabase(*s, f.residue(*s)))
                    .collect()
            })
            .collect()
    }

    fn slot(&self, ms2: bool) -> usize {
        usize::from(ms2 && self.load_rt)
    }
}

impl Predictor for PeptDeep {
    fn prefix(&self) -> &str {
        "pdeep"
    }
    fn ions(&self) -> &[Ion] {
        if self.load_ms2 {
            &PDEEP_IONS
        } else {
            &[]
        }
    }
    fn has_rt(&self) -> bool {
        self.load_rt
    }
    fn supports_rt(&self, f: &Form) -> bool {
        self.load_rt && self.supported(f)
    }
    fn supports_ms2(&self, f: &Form, z: u8) -> bool {
        self.load_ms2 && z > 0 && f.seq.len() >= 2 && self.supported(f)
    }
    fn batch_key(&self, f: &Form) -> usize {
        f.seq.len()
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        let mut s = Vec::new();
        if self.load_rt {
            s.push(self.engine.load(&self.dir, PEPTDEEP_FILES[0])?);
        }
        if self.load_ms2 {
            s.push(self.engine.load(&self.dir, PEPTDEEP_FILES[1])?);
        }
        Ok(s)
    }
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let names = Self::names(forms);
        let len = forms[0].seq.len();
        let batch = pack_rt_batch(&self.peptides(forms, &names), len, self.meta.mod_dim)?;
        let out = s[self.slot(false)].run(&batch.as_inputs())?;
        let first = out
            .into_iter()
            .next()
            .ok_or_else(|| Error::Inference("PeptDeep RT produced no output".into()))?;
        Ok(first.data)
    }
    fn ms2(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        let len = items[0].0.seq.len();
        let forms: Vec<&Form> = items.iter().map(|(f, _)| *f).collect();
        let charges: Vec<u8> = items.iter().map(|(_, z)| *z).collect();
        let names = Self::names(&forms);
        let batch = pack_ms2_batch(
            &self.peptides(&forms, &names),
            &charges,
            len,
            self.meta.mod_dim,
            self.nce,
            self.instrument,
        )?;
        let outs = s[self.slot(true)].run(&batch.as_inputs())?;
        let out = outs
            .first()
            .ok_or_else(|| Error::Inference("PeptDeep MS2 produced no output".into()))?;
        if out.shape.len() != 3 || out.shape[1] != len - 1 {
            return Err(Error::Inference(format!(
                "PeptDeep MS2 output shape {:?}, expected [batch, {}, columns]",
                out.shape,
                len - 1
            )));
        }
        let (rows, ncol) = (out.shape[1], out.shape[2]);
        Ok((0..items.len())
            .map(|b| {
                let mut v = Vec::with_capacity(rows * 4);
                for r in 0..rows {
                    for (k, &c) in self.cols.iter().enumerate() {
                        let x = out.data[(b * rows + r) * ncol + c].max(0.0);
                        v.push(if PDEEP_IONS[k].1 > charges[b] { 0.0 } else { x });
                    }
                }
                v
            })
            .collect())
    }
}

pub const DEEPLC_FILE: &str = "deeplc_rt.json";

pub struct DeepLc {
    dir: PathBuf,
    engine: Engine,
}

impl DeepLc {
    pub fn new(dir: &Path, engine: Engine) -> Result<Self> {
        if !dir.join(DEEPLC_FILE).is_file() {
            return Err(Error::InvalidArg(format!(
                "DeepLC model file {} not found",
                dir.join(DEEPLC_FILE).display()
            )));
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            engine,
        })
    }

    pub fn peptide(f: &Form) -> DeepLcPeptide<'_> {
        let site = |s: usize, m: Mod| match m {
            m if m.nterm_residues().is_some() => 1,
            _ => s,
        };
        DeepLcPeptide {
            sequence: &f.seq,
            mods: f
                .mods
                .iter()
                .map(|&(s, m)| (site(s, m), m.composition()))
                .collect(),
        }
    }
}

impl Predictor for DeepLc {
    fn prefix(&self) -> &str {
        "deeplc"
    }
    fn ions(&self) -> &[Ion] {
        &[]
    }
    fn has_rt(&self) -> bool {
        true
    }
    fn supports_rt(&self, f: &Form) -> bool {
        deeplc::encode(&Self::peptide(f)).is_ok()
    }
    fn supports_ms2(&self, _: &Form, _: u8) -> bool {
        false
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(vec![self.engine.load(&self.dir, DEEPLC_FILE)?])
    }
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let peps: Vec<DeepLcPeptide<'_>> = forms.iter().map(|f| Self::peptide(f)).collect();
        let inputs = deeplc::pack_batch(&peps)?;
        let out = s[0].run(&inputs)?;
        let first = out
            .into_iter()
            .next()
            .ok_or_else(|| Error::Inference("DeepLC produced no output".into()))?;
        Ok(first.data)
    }
    fn ms2(&self, _: &mut [OnnxSession], _: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        Err(Error::InvalidArg("DeepLC has no MS2 model".into()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ccs_to_mobility_matches_alphabase() {
        // alphabase 1.9.0 peptide.mobility.ccs_to_mobility_bruker(
        //     np.array([370.89905, 500.0]), np.array([2, 3]), np.array([799.4, 650.0]))
        let cases = [
            (370.89905, 2, 799.4, 0.9180864503241019),
            (500.0, 3, 650.0, 0.8263818617867841),
        ];
        for (ccs, z, mz, want) in cases {
            let got = ccs_to_mobility_bruker(ccs, z, mz);
            assert!(
                (got - want).abs() < 1e-12,
                "{ccs} {z} {mz}: {got} vs {want}"
            );
        }
        assert!(ccs_to_mobility_bruker(400.0, 0, 500.0).is_nan());
    }

    fn engine() -> Engine {
        Engine {
            kind: BackendKind::Tract,
            opts: BackendOptions::default(),
        }
    }

    #[test]
    fn native_ms2_predicts_the_four_plain_channels_per_site() {
        let buf = std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/fixtures/ms2_native/tiny.ams2"
        ))
        .unwrap();
        let p = NativeMs2::from_bytes(&buf, Some(28.0), "HCD-FTMS", "Q Exactive").unwrap();
        assert_eq!(p.prefix(), "andesms2");
        assert_eq!(p.ions().len(), 4);
        let (f, _) = form::parse_peptide("K.PEPM+15.99491TIDEK.R").unwrap();
        assert!(p.supports_ms2(&f, 2));
        assert!(!p.supports_ms2(&f, 0));
        let out = p.ms2(&mut [], &[(&f, 2), (&f, 3)]).unwrap();
        let sites = f.seq.len() - 1;
        assert_eq!(out.len(), 2);
        assert!(out.iter().all(|v| v.len() == sites * 4));
        assert!(out.iter().flatten().all(|x| x.is_finite()));
        assert!(p.rt(&mut [], &[&f]).is_err());
    }

    #[test]
    fn missing_model_files_are_named_in_the_error() {
        let dir = tempfile::tempdir().unwrap();
        let e = PeptDeep::new(dir.path(), 30.0, "QE", engine(), false, true)
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains("peptdeep_ms2_dynamic.json"), "{e}");
        let e = DeepLc::new(dir.path(), engine()).err().unwrap().to_string();
        assert!(e.contains("deeplc_rt.json"), "{e}");
        let e = engine()
            .load(dir.path(), "x.json")
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains("x.json"), "{e}");
    }

    #[test]
    fn peptdeep_marks_forms_with_unknown_mods_unsupported() {
        let dir = tempfile::tempdir().unwrap();
        for f in &PEPTDEEP_FILES[..2] {
            std::fs::write(dir.path().join(f), "{}").unwrap();
        }
        let meta = r#"{"mod_dim": 2, "mods": {"Carbamidomethyl@C": [1.0, 0.0]},
            "ms2_frag_types": ["b_z1","b_z2","y_z1","y_z2"],
            "instrument_index": {"QE": 0}, "unknown_instrument_index": 7}"#;
        std::fs::write(dir.path().join(PEPTDEEP_FILES[2]), meta).unwrap();
        let p = PeptDeep::new(dir.path(), 30.0, "qe", engine(), true, true).unwrap();
        let (cam, _) = form::parse_peptide("K.PEPC+57.02146K.R").unwrap();
        let (ox, _) = form::parse_peptide("K.PEPM+15.99491K.R").unwrap();
        assert!(p.supports_rt(&cam) && p.supports_ms2(&cam, 2));
        assert!(!p.supports_rt(&ox) && !p.supports_ms2(&ox, 2));
        assert!(!p.supports_ms2(&cam, 0));
        let rt_only = PeptDeep::new(dir.path(), 30.0, "QE", engine(), true, false).unwrap();
        assert!(rt_only.ions().is_empty() && !rt_only.supports_ms2(&cam, 2));
    }
}

#[cfg(test)]
mod foundation_tests {
    use super::{
        predict_form, FoundationBatch, FoundationFeaturizer, FoundationInput, FoundationOnnx,
        FoundationPrediction, FoundationPredictor,
    };
    use crate::predictors::form::parse_peptide;
    use crate::Result;

    struct Stub;

    impl FoundationPredictor for Stub {
        fn predict(&self, input: FoundationInput<'_>) -> Result<FoundationPrediction> {
            assert_eq!(input.batch.inputs[0].name, "sequence");
            Ok(FoundationPrediction {
                rt: 1.0,
                ccs: 2.0,
                ms2: vec![3.0],
            })
        }
    }

    struct FormFeaturizer;

    impl FoundationFeaturizer for FormFeaturizer {
        fn featurize(&self, form: &super::form::Form) -> Result<FoundationBatch> {
            crate::NamedTensor::new(
                "sequence",
                vec![1, form.seq.len()],
                vec![0.0; form.seq.len()],
            )
            .map(|input| FoundationBatch {
                inputs: vec![input],
            })
        }
    }

    #[test]
    fn foundation_output_mapping_preserves_ms2_vector() {
        let outputs = vec![
            crate::NamedTensor::new("rt", vec![1], vec![12.5]).unwrap(),
            crate::NamedTensor::new("ccs", vec![1], vec![218.0]).unwrap(),
            crate::NamedTensor::new("ms2", vec![1, 3], vec![0.1, 0.2, 0.3]).unwrap(),
        ];
        assert_eq!(FoundationOnnx::output(&outputs, "rt").unwrap(), vec![12.5]);
        assert_eq!(
            FoundationOnnx::output(&outputs, "ccs").unwrap(),
            vec![218.0]
        );
        assert_eq!(
            FoundationOnnx::output(&outputs, "ms2").unwrap(),
            vec![0.1, 0.2, 0.3]
        );
        assert!(FoundationOnnx::output(&outputs, "missing").is_err());
    }
    #[test]
    fn foundation_output_shape_exposes_dynamic_cleavages() {
        let output = crate::NamedTensor::new("ms2", vec![4, 11, 8], vec![0.0; 4 * 11 * 8]).unwrap();
        assert_eq!(output.shape[1], 11);
        assert_eq!(output.batch_size(), 4);
    }

    #[test]
    fn foundation_boundary_returns_all_outputs_together() {
        let predictor: &dyn FoundationPredictor = &Stub;
        let prediction = FoundationPrediction {
            rt: 1.0,
            ccs: 2.0,
            ms2: vec![3.0],
        };
        assert_eq!(prediction.rt, 1.0);
        assert_eq!(prediction.ccs, 2.0);
        assert_eq!(prediction.ms2, vec![3.0]);
        let _ = predictor;
    }

    #[test]
    fn form_prediction_uses_the_featurizer_and_shared_predictor_boundary() {
        let (form, _) = parse_peptide("K.PEPTIDE.R").expect("fixture peptide parses");
        let prediction = predict_form(&Stub, &form, &FormFeaturizer).unwrap();
        assert_eq!(prediction.rt, 1.0);
        assert_eq!(prediction.ccs, 2.0);
        assert_eq!(prediction.ms2, vec![3.0]);
    }
}

#[cfg(test)]
mod instrument_context_tests {
    use super::{parse_instrument_contexts, resolve_instrument_context};

    const TSV: &str = "instrument_id\tkey\n0\tunknown\n1\tunknown|faims\n2\tunknown|hcd\n\
        3\tunknown|ethcd\n10\tOrbitrap Astral|hcd\n11\tOrbitrap Astral|hcd|faims\n\
        20\tLTQ Orbitrap Velos/ETD|uvpd|ms2=orbitrap\n\
        21\tLTQ Orbitrap Velos/ETD|uvpd|ms2=orbitrap|faims\n";

    #[test]
    fn resolves_like_openms() {
        let t = parse_instrument_contexts(TSV);
        assert_eq!(t.len(), 8, "header row is skipped");
        let r = |k: &str| resolve_instrument_context(&t, k);
        // Exact keys, including faims and ms2= variants.
        assert_eq!(r("Orbitrap Astral|hcd|faims"), Some(11));
        assert_eq!(
            r("LTQ Orbitrap Velos/ETD|uvpd|ms2=orbitrap|faims"),
            Some(21)
        );
        // Untrained faims / analyzer variants fall back to the base context, one segment at a time.
        assert_eq!(r("Orbitrap Astral|hcd|ms2=orbitrap|faims"), Some(10));
        assert_eq!(r("Orbitrap Astral|hcd|ms2=astral"), Some(10));
        assert_eq!(
            r("LTQ Orbitrap Velos/ETD|uvpd|ms2=orbitrap|faims|faims"),
            Some(21)
        );
        // Unknown instrument: unknown|<activation>, after stripping faims/ms2= (not "unknown|faims").
        assert_eq!(r("Exploris 480|hcd|faims"), Some(2));
        assert_eq!(r("Exploris 480|ethcd|ms2=orbitrap"), Some(3));
        // Unknown activation, or no activation at all: plain unknown.
        assert_eq!(r("Exploris 480|cid"), Some(0));
        assert_eq!(r("Exploris 480"), Some(0));
        assert_eq!(r(""), None);
    }

    /// Cross-check against OpenMS output: `FOUNDATION_CONTEXT_TSV` (instrument_contexts.tsv) and
    /// `FOUNDATION_CONTEXT_OPENMS` (`key<TAB>id|none` lines from OpenMS
    /// `resolveFoundationInstrumentContext`).
    #[test]
    fn matches_openms_resolver_when_available() {
        let (Some(tsv), Some(openms)) = (
            std::env::var_os("FOUNDATION_CONTEXT_TSV"),
            std::env::var_os("FOUNDATION_CONTEXT_OPENMS"),
        ) else {
            return;
        };
        let t = parse_instrument_contexts(&std::fs::read_to_string(tsv).unwrap());
        let text = std::fs::read_to_string(openms).unwrap();
        let mut n = 0;
        for line in text.lines() {
            let (key, want) = line.rsplit_once('\t').unwrap();
            let got =
                resolve_instrument_context(&t, key).map_or("none".to_owned(), |v| v.to_string());
            assert_eq!(got, want, "key {key:?}");
            n += 1;
        }
        assert!(n > 0);
        eprintln!("matched OpenMS on {n} keys");
    }
}
