//! Experimental: each target row's quantity at its expected retention time from the study's
//! other runs (the anchor), beside the quantity at its own apex. `andes quant extract` reads a
//! run's anchors from `<quant-dir>/dia_pass2/anchors/<stem>.tsv` (peptide, charge, RT in
//! minutes, tab-separated, a header line) when the file exists, and writes the anchored
//! quantities to `<quant-dir>/dia_pass2/xfer/<stem>.anchor.tsv`.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use super::quantity::row_quantity;
use super::{ms1_row_quantity, IonQuant, Nominee, Trace, CYCLES};

/// A row's quantity over the window reached from its anchor cycle.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct AnchorQuant {
    /// Retention-time range (min) of the anchored quantity window.
    pub(crate) rt_min: [f32; 2],
    pub(crate) ions: IonQuant,
    pub(crate) ms1: Option<f64>,
}

/// The quantity of a traced row over the window reached from the valid cycle nearest `anchor`
/// (minutes; `tt` the traced cycles' RT); `None` when the anchor lies outside the valid traced
/// cycles or the window has no contained peak.
pub(super) fn anchor_quantity(
    t: &Trace,
    nj: usize,
    tt: &[f64; CYCLES],
    anchor: f64,
    half: usize,
) -> Option<AnchorQuant> {
    let valid: Vec<usize> = (0..CYCLES).filter(|&k| t.valid[k]).collect();
    let (&first, &last) = (valid.first()?, valid.last()?);
    if !(tt[first]..=tt[last]).contains(&anchor) {
        return None;
    }
    let k = valid
        .iter()
        .copied()
        .min_by(|&a, &b| (tt[a] - anchor).abs().total_cmp(&(tt[b] - anchor).abs()))?;
    let (q, win) = row_quantity(t, nj, k, half);
    let win = win?;
    Some(AnchorQuant {
        rt_min: [tt[win.start] as f32, tt[win.end - 1] as f32],
        ions: q.ions?,
        ms1: None,
    })
}

/// Sets the MS1 quantity of an anchored window.
pub(super) fn anchor_ms1(a: &mut AnchorQuant, m1: &quant::Ms1RunIndex, n: &Nominee) {
    a.ms1 = ms1_row_quantity(m1, n, f64::from(a.rt_min[0]), f64::from(a.rt_min[1]));
}

/// The anchors of a run: (peptide, charge) -> RT (min).
pub(crate) fn read_anchors(path: &Path) -> Result<HashMap<(String, u8), f64>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("read {}: {e}", path.display()))?;
    let mut out = HashMap::new();
    for (i, line) in text.lines().enumerate().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let parsed = (f.len() == 3)
            .then(|| Some((f[0].to_string(), f[1].parse::<u8>().ok()?, f[2].parse::<f64>().ok()?)))
            .flatten();
        let (p, z, rt) = parsed.ok_or_else(|| format!("{}: line {}: not peptide, charge, RT", path.display(), i + 1))?;
        out.insert((p, z), rt);
    }
    Ok(out)
}

/// Writes the anchored quantities of the target rows with one.
pub(crate) fn write_anchored(path: &Path, noms: &[Nominee], anchored: &[Option<AnchorQuant>]) -> Result<usize, String> {
    let file = std::fs::File::create(path).map_err(|e| format!("create {}: {e}", path.display()))?;
    let mut w = std::io::BufWriter::new(file);
    let join = |v: &[f32]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
    let mut n = 0;
    writeln!(w, "peptide\tcharge\txfer\tanchor_rt\trt_lo\trt_hi\tms1\tarea\tbackground\tcorr")
        .map_err(|e| format!("write {}: {e}", path.display()))?;
    for (nom, a) in noms.iter().zip(anchored) {
        let Some(a) = a else { continue };
        let k = usize::from(a.ions.n);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            nom.peptide,
            nom.charge,
            u8::from(nom.xfer),
            nom.anchor_rt,
            a.rt_min[0],
            a.rt_min[1],
            a.ms1.map_or(f64::NAN, |v| v),
            join(&a.ions.area[..k]),
            join(&a.ions.background[..k]),
            join(&a.ions.corr[..k]),
        )
        .map_err(|e| format!("write {}: {e}", path.display()))?;
        n += 1;
    }
    w.flush().map_err(|e| format!("write {}: {e}", path.display()))?;
    Ok(n)
}
