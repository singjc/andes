//! Experimental (branch exp/ion-mix): a joint mixture of the rows of one isolation window over
//! the raw peaks of their quantity windows, for quantification.
//!
//! Every peak a row's ion meets in a cycle of its quantity window is one observation, shared
//! by every candidate row whose ion meets the same peak in the same cycle; a predicted ion
//! without a peak is an observation of 0 for its row alone. A candidate p predicts
//! `a_p × pred_pj × g_p(c)` at its ion j in cycle c, with `g_p` a Gaussian at the centre of its
//! quantity window whose full width at half maximum is the run's learned width. An observation
//! is the peak less the mean background of the candidates' ions on it, floored at 0. The
//! amplitudes `a` are the non-negative least-squares fit over the window (coordinate descent).
//! A row's deconvolved ion area sums, over its window, the ion's intensity above its background
//! times the row's share of the peak: its prediction over the summed prediction of the
//! candidates on the peak. A target row outside the candidate set is fitted alone and shares
//! its peaks with the fitted candidates.

use std::collections::HashMap;
use std::io::Write;
use std::ops::Range;
use std::path::Path;

use super::{confident, Nominee, Pass2, Trace, TOP_IONS};

/// Candidate sets: every target row, the confident and transferred targets, every row with
/// decoys (a decoy takes signal the way a false target does).
pub(crate) const SETS: usize = 3;
pub(crate) const SET_NAMES: [&str; SETS] = ["tgt", "conf", "all"];
const MAX_SWEEPS: usize = 100;
const CONVERGED: f64 = 1e-4;
/// Full width at half maximum over the standard deviation of a Gaussian.
const FWHM_PER_SD: f64 = 2.354_820_045;
const NO_PEAK: u32 = u32::MAX;

/// One row of a window with a quantity window: its ions' intensities and peak ids over the
/// window's cycles (cycle-major, `nj` ions each).
pub(super) struct MixRow {
    pub(super) k: usize,
    member: [bool; SETS],
    decoy: bool,
    start: i64,
    len: usize,
    nj: usize,
    pred: [f32; TOP_IONS],
    bg: [f32; TOP_IONS],
    x: Vec<f32>,
    peak: Vec<u32>,
}

/// Fitted amplitude and deconvolved ion areas of a row, per candidate set.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct MixOut {
    pub(crate) amp: [f32; SETS],
    pub(crate) area: [[f32; TOP_IONS]; SETS],
}

pub(super) fn mix_row(k: usize, n: &Nominee, t: &Trace, win: &Range<usize>, bg: &[f32; TOP_IONS]) -> MixRow {
    let nj = n.ions.len().min(TOP_IONS);
    let mut pred = [0f32; TOP_IONS];
    for (p, &(_, i)) in pred.iter_mut().zip(&n.ions) {
        *p = i;
    }
    let mut x = Vec::with_capacity(win.len() * nj);
    let mut peak = Vec::with_capacity(win.len() * nj);
    for c in win.clone() {
        x.extend_from_slice(&t.x[c][..nj]);
        peak.extend_from_slice(&t.peak[c][..nj]);
    }
    let target = !n.decoy;
    MixRow {
        k,
        member: [target, target && (confident(n) || n.xfer), true],
        decoy: n.decoy,
        start: (t.c0 + win.start as isize) as i64,
        len: win.len(),
        nj,
        pred,
        bg: *bg,
        x,
        peak,
    }
}

/// The mixture of one window's rows for every candidate set, aligned with `rows`, and the
/// coordinate-descent sweeps summed over the sets.
pub(super) fn fit_window(rows: &[MixRow], half: usize) -> (Vec<MixOut>, usize) {
    let mut out = vec![MixOut::default(); rows.len()];
    let sd = (half as f64 / FWHM_PER_SD).max(0.5);
    let mut sweeps = 0;
    for s in 0..SETS {
        sweeps += fit_set(rows, s, sd, &mut out);
    }
    (out, sweeps)
}

fn fit_set(rows: &[MixRow], s: usize, sd: f64, out: &mut [MixOut]) -> usize {
    let used: Vec<usize> = (0..rows.len()).filter(|&r| rows[r].member[s] || !rows[r].decoy).collect();
    let mut key_ix: HashMap<u64, u32> = HashMap::new();
    let (mut y, mut bg_sum, mut hits): (Vec<f64>, Vec<f64>, Vec<u32>) = (Vec::new(), Vec::new(), Vec::new());
    let mut off = vec![0usize];
    let (mut e_obs, mut e_coef, mut e_ion, mut e_c): (Vec<u32>, Vec<f64>, Vec<u8>, Vec<u32>) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for &r in &used {
        let row = &rows[r];
        let mid = (row.len as f64 - 1.0) / 2.0;
        for c in 0..row.len {
            let z = (c as f64 - mid) / sd;
            let g = (-0.5 * z * z).exp();
            for j in 0..row.nj {
                let p = f64::from(row.pred[j]);
                if !(p > 0.0 && p.is_finite()) {
                    continue;
                }
                let id = row.peak[c * row.nj + j];
                let obs = if id == NO_PEAK {
                    NO_PEAK
                } else {
                    let key = ((row.start + c as i64) as u64) << 32 | u64::from(id);
                    let o = *key_ix.entry(key).or_insert_with(|| {
                        y.push(0.0);
                        bg_sum.push(0.0);
                        hits.push(0);
                        (y.len() - 1) as u32
                    });
                    if row.member[s] {
                        y[o as usize] = f64::from(row.x[c * row.nj + j]);
                        bg_sum[o as usize] += f64::from(row.bg[j]);
                        hits[o as usize] += 1;
                    }
                    o
                };
                e_obs.push(obs);
                e_coef.push(p * g);
                e_ion.push(j as u8);
                e_c.push(c as u32);
            }
        }
        off.push(e_obs.len());
    }
    let yp: Vec<f64> = (0..y.len())
        .map(|o| if hits[o] == 0 { 0.0 } else { (y[o] - bg_sum[o] / f64::from(hits[o])).max(0.0) })
        .collect();
    let n = used.len();
    let den: Vec<f64> = (0..n).map(|u| e_coef[off[u]..off[u + 1]].iter().map(|c| c * c).sum()).collect();
    let own_y = |u: usize, e: usize| -> f64 {
        let row = &rows[used[u]];
        let j = e_ion[e] as usize;
        (f64::from(row.x[e_c[e] as usize * row.nj + j]) - f64::from(row.bg[j])).max(0.0)
    };
    let mut amp = vec![0f64; n];
    let mut mu = vec![0f64; y.len()];
    for u in 0..n {
        if den[u] <= 0.0 {
            continue;
        }
        let member = rows[used[u]].member[s];
        let num: f64 = (off[u]..off[u + 1])
            .map(|e| {
                let v = if e_obs[e] == NO_PEAK {
                    0.0
                } else if member {
                    yp[e_obs[e] as usize]
                } else {
                    own_y(u, e)
                };
                e_coef[e] * v
            })
            .sum();
        amp[u] = (num / den[u]).max(0.0);
        if member {
            for e in off[u]..off[u + 1] {
                if e_obs[e] != NO_PEAK {
                    mu[e_obs[e] as usize] += amp[u] * e_coef[e];
                }
            }
        }
    }
    let members: Vec<usize> = (0..n).filter(|&u| rows[used[u]].member[s] && den[u] > 0.0).collect();
    let mut sweeps = 0;
    for _ in 0..MAX_SWEEPS {
        sweeps += 1;
        let (mut change, mut scale) = (0.0, 0.0);
        for &u in &members {
            let mut num = 0.0;
            for e in off[u]..off[u + 1] {
                if e_obs[e] != NO_PEAK {
                    let o = e_obs[e] as usize;
                    num += e_coef[e] * (yp[o] - mu[o] + amp[u] * e_coef[e]);
                }
            }
            let new = (num / den[u]).max(0.0);
            let d = new - amp[u];
            if d != 0.0 {
                for e in off[u]..off[u + 1] {
                    if e_obs[e] != NO_PEAK {
                        mu[e_obs[e] as usize] += d * e_coef[e];
                    }
                }
                amp[u] = new;
            }
            change += d.abs() * den[u].sqrt();
            scale += new * den[u].sqrt();
        }
        if change <= CONVERGED * scale {
            break;
        }
    }
    for (u, &r) in used.iter().enumerate() {
        let member = rows[r].member[s];
        let mut area = [0f32; TOP_IONS];
        for e in off[u]..off[u + 1] {
            if e_obs[e] == NO_PEAK {
                continue;
            }
            let o = e_obs[e] as usize;
            let mine = amp[u] * e_coef[e];
            let total = if member { mu[o] } else { mu[o] + mine };
            let share = if total > 0.0 {
                mine / total
            } else if member && hits[o] > 0 {
                1.0 / f64::from(hits[o])
            } else {
                1.0
            };
            area[e_ion[e] as usize] += (own_y(u, e) * share) as f32;
        }
        out[r].amp[s] = amp[u] as f32;
        out[r].area[s] = area;
    }
    sweeps
}

/// Experimental sidecar of the kept target rows with per-ion quantities, as TSV: peptide,
/// charge, transferred (0/1) and per candidate set the fitted amplitude and the deconvolved
/// ion areas (in the order of the per-ion quantity columns).
pub(crate) fn write_sidecar(path: &Path, noms: &[Nominee], p2: &Pass2) -> Result<(), String> {
    let err = |e: std::io::Error| format!("{}: {e}", path.display());
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).map_err(err)?);
    let head: Vec<String> = SET_NAMES.iter().flat_map(|s| [format!("amp_{s}"), format!("area_{s}")]).collect();
    writeln!(w, "peptide\tcharge\txfer\t{}", head.join("\t")).map_err(err)?;
    let ok = p2.col("p2_ok");
    for (i, n) in noms.iter().enumerate() {
        let Some(ions) = p2.quant[i].ions.filter(|_| ok[i] > 0.0 && !n.decoy) else {
            continue;
        };
        let m = p2.mix[i].unwrap_or_default();
        let nj = usize::from(ions.n);
        let mut line = format!("{}\t{}\t{}", n.peptide, n.charge, u8::from(n.xfer));
        for s in 0..SETS {
            let a: Vec<String> = m.area[s][..nj].iter().map(|v| format!("{v:.6e}")).collect();
            line.push_str(&format!("\t{:.6e}\t{}", m.amp[s], a.join(",")));
        }
        writeln!(w, "{line}").map_err(err)?;
    }
    w.flush().map_err(err)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(k: usize, start: i64, x: Vec<f32>, peak: Vec<u32>, pred: &[f32], decoy: bool) -> MixRow {
        let nj = pred.len();
        let mut p = [0f32; TOP_IONS];
        p[..nj].copy_from_slice(pred);
        MixRow {
            k,
            member: [!decoy, !decoy, true],
            decoy,
            start,
            len: x.len() / nj,
            nj,
            pred: p,
            bg: [0.0; TOP_IONS],
            x,
            peak,
        }
    }

    #[test]
    fn a_lone_row_keeps_its_areas() {
        let r = row(0, 10, vec![2.0, 1.0, 4.0, 2.0, 2.0, 1.0], vec![1, 2, 3, 4, 5, 6], &[1.0, 0.5], false);
        let (out, _) = fit_window(&[r], 3);
        assert_eq!(out[0].area[0][..2], [8.0, 4.0]);
        assert!(out[0].amp[0] > 0.0);
    }

    #[test]
    fn a_shared_peak_is_split_by_the_fitted_amplitudes() {
        let a = row(0, 0, vec![10.0, 14.0], vec![7, 1], &[1.0, 1.0], false);
        let b = row(1, 0, vec![10.0, 4.0], vec![7, 2], &[1.0, 1.0], false);
        let (out, _) = fit_window(&[a, b], 1);
        let (sa, sb) = (out[0].area[0][0], out[1].area[0][0]);
        assert!((sa + sb - 10.0).abs() < 1e-3, "the shared peak is split, not doubled");
        assert!(sa > 2.0 * sb, "the stronger row gets the larger share: {sa} {sb}");
        assert_eq!(out[0].area[0][1], 14.0);
    }

    #[test]
    fn a_decoy_takes_signal_only_in_the_set_that_holds_it() {
        let t = row(0, 0, vec![10.0, 10.0], vec![7, 1], &[1.0, 1.0], false);
        let d = row(1, 0, vec![10.0, 0.0], vec![7, NO_PEAK], &[1.0, 1.0], true);
        let (out, _) = fit_window(&[t, d], 1);
        assert_eq!(out[0].area[0][0], 10.0);
        assert!(out[0].area[2][0] < 10.0);
    }
}
