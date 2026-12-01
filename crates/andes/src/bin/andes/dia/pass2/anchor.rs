//! A target row's quantity window moved to its anchor: the precursor's retention time in the run
//! expected from the study's other runs (`andes quant extract`, [`crate::dia::transfer`]). When
//! the window reached from the row's best cycle does not hold the anchor, the row may have
//! integrated another peak than the study's other runs did. The window reached from the valid
//! traced cycle nearest the anchor ([`row_quantity`]) replaces it when the row's ions co-elute
//! better there: the mean co-elution correlation of its [`CO_ELUTING_IONS`] best co-eluting ions
//! is higher in the anchored window than in its own.
//!
//! Every row with an anchor, target or decoy by the same rule, also gets the anchor evidence
//! columns [`EVIDENCE_COLUMNS`] ([`evidence`]): how far its best cycle lies from the anchor and
//! how strong its fragment evidence is at the anchor, so the learned score sees the study's
//! retention time of the precursor next to the run's own evidence.

use std::ops::Range;

use super::quantity::row_quantity;
use super::{RowQuant, Trace, CO_ELUTING_IONS, CYCLES, LLR_FLOOR};

/// Names of the anchor evidence columns, in table order; only a table with anchors has them.
pub(crate) const EVIDENCE_COLUMNS: [&str; 2] = ["p2_anc_d", "p2_anc_llr"];

/// The traced cycle nearest `anchor` (minutes; `tt` the traced cycles' RT) among the `valid`
/// ones; `None` when the anchor is not finite or lies outside the valid traced cycles.
fn anchor_cycle(valid: &[bool; CYCLES], tt: &[f64; CYCLES], anchor: f64) -> Option<usize> {
    let ks: Vec<usize> = (0..CYCLES).filter(|&k| valid[k]).collect();
    let (&first, &last) = (ks.first()?, ks.last()?);
    if !anchor.is_finite() || !(tt[first]..=tt[last]).contains(&anchor) {
        return None;
    }
    ks.into_iter()
        .min_by(|&a, &b| (tt[a] - anchor).abs().total_cmp(&(tt[b] - anchor).abs()))
}

/// Anchor evidence of a row ([`EVIDENCE_COLUMNS`]) from its per-cycle log-likelihood ratios
/// `lc`, the `valid` traced cycles and their RTs `tt`, its best cycle `best`, its `anchor`
/// (minutes; NaN without one) and the run's quantity half-width `half` (cycles):
/// - `p2_anc_d`: cycles between the best cycle and the valid traced cycle nearest the anchor;
///   [`CYCLES`], farther than any traced cycle, when the anchor lies outside them or is missing;
/// - `p2_anc_llr`: the highest per-cycle log-likelihood ratio within `half` cycles of that
///   cycle; [`LLR_FLOOR`] when the anchor lies outside the traced cycles or is missing.
pub(super) fn evidence(
    lc: &[f64; CYCLES],
    valid: &[bool; CYCLES],
    tt: &[f64; CYCLES],
    best: usize,
    anchor: f64,
    half: usize,
) -> [f32; 2] {
    let Some(k) = anchor_cycle(valid, tt, anchor) else {
        return [CYCLES as f32, LLR_FLOOR as f32];
    };
    let at = (k.saturating_sub(half)..=(k + half).min(CYCLES - 1))
        .filter(|&c| valid[c])
        .map(|c| lc[c])
        .fold(LLR_FLOOR, f64::max);
    [best.abs_diff(k) as f32, at as f32]
}

/// Mean of the [`CO_ELUTING_IONS`] highest finite ion correlations of a quantity; NaN without one.
fn co_elution(q: &RowQuant) -> f64 {
    let Some(ions) = &q.ions else {
        return f64::NAN;
    };
    let mut c: Vec<f64> = ions.corr[..usize::from(ions.n)]
        .iter()
        .map(|&v| f64::from(v))
        .filter(|v| v.is_finite())
        .collect();
    c.sort_by(|a, b| b.total_cmp(a));
    c.truncate(CO_ELUTING_IONS);
    if c.is_empty() {
        f64::NAN
    } else {
        c.iter().sum::<f64>() / c.len() as f64
    }
}

/// The row's quantity and window at `anchor` (minutes; `tt` the traced cycles' RT) in place of
/// its own quantity `own` over the window `own_window`; `None` (keep the own) without an own
/// window, when the own window holds the anchor, when the anchor lies outside the valid traced
/// cycles, when the window reached from it has no contained peak, or when the ions co-elute no
/// better there.
pub(super) fn moved_to_anchor(
    t: &Trace,
    nj: usize,
    tt: &[f64; CYCLES],
    anchor: f64,
    half: usize,
    own: &RowQuant,
    own_window: Option<&Range<usize>>,
) -> Option<(RowQuant, Range<usize>)> {
    let w = own_window?;
    if !anchor.is_finite() || (tt[w.start]..=tt[w.end - 1]).contains(&anchor) {
        return None;
    }
    let k = anchor_cycle(&t.valid, tt, anchor)?;
    let (q, win) = row_quantity(t, nj, k, half);
    let win = win?;
    (co_elution(&q) > co_elution(own)).then_some((q, win))
}
