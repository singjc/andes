//! EXPERIMENT (do not merge): the per-run semi-supervised peak choice of `ANDES_EXP_PEAK_SSL=1`.
//!
//! Every nominee of the run (targets and decoys, transferred nominees left out) offers its
//! presence-LLR apex and up to [`peaks::MAX_PEAKS`] consensus peaks. A linear discriminant over
//! the candidates' pass-2 columns ([`COLUMNS`]) picks one candidate per nominee. It is fitted on
//! [`FOLDS`] residue-composition folds of the run's nominees and applied to the held-out fold.
//! Each fit starts from `p2_llr`, keeps each training nominee's best candidate, and fits
//! the best candidates of the targets at q ≤ [`Q`] (target-decoy counts on those best
//! candidates) against the best candidates of all decoys. This repeats for [`ITERS`] rounds,
//! as in mProphet (Reiter et al., Nat Methods 2011) and OpenDIA's peak-group scoring. The offline screen on the
//! exp/dia-multipeak2 candidate dump (peak_choice_screen.py, arm ssl_max_run) is the reference.

use std::collections::HashMap;

use quant::Ms1RunIndex;
use rayon::prelude::*;

use super::{
    candidates, col_ix, features_at, ms1_columns, peaks, presence_apex, presence_llr, trace, Nominee, Window,
    COLUMNS, TOP_IONS,
};

/// Cross-fit folds of the run's nominees.
const FOLDS: usize = 3;
/// Semi-supervised rounds of each fold's fit.
const ITERS: usize = 3;
/// Target-decoy q-value of the positives of a round.
const Q: f64 = 0.01;
/// Positives and negatives each fit needs; with fewer the run keeps the presence-LLR apex.
const MIN_ROWS: f64 = 50.0;
/// Pass-2 columns left out: the window-sharing columns are set after the choice, `p2_ok` is
/// constant and `p2_rtstar` is the absolute RT.
const LEFT_OUT: [&str; 5] = ["p2_shared", "p2_lone", "p2_lone_gap", "p2_ok", "p2_rtstar"];
/// Columns of the discriminant: [`COLUMNS`] less [`LEFT_OUT`], then |`p2_rterr`| and its square.
const DIM: usize = COLUMNS.len() - LEFT_OUT.len() + 2;

/// Fold of a precursor from its residue composition, so a target and its decoy share a fold.
fn fold(seq: &str) -> usize {
    (peaks::composition_hash(seq) % FOLDS as u64) as usize
}

/// Index of a kept pass-2 column in the discriminant's row.
fn row_ix(name: &str) -> usize {
    COLUMNS.iter().filter(|c| !LEFT_OUT.contains(c)).position(|c| *c == name).unwrap_or(0)
}

/// The discriminant's row of a candidate's column values (non-finite values as 0).
fn row(vals: &[f32; COLUMNS.len()]) -> [f32; DIM] {
    let mut x = [0f32; DIM];
    let mut i = 0;
    for (name, v) in COLUMNS.iter().zip(vals) {
        if !LEFT_OUT.contains(name) {
            x[i] = if v.is_finite() { *v } else { 0.0 };
            i += 1;
        }
    }
    let e = vals[col_ix("p2_rterr")];
    let e = if e.is_finite() { e } else { 0.0 };
    x[DIM - 2] = e.abs();
    x[DIM - 1] = e * e;
    x
}

/// Candidate rows of the run: per nominee its `refs` index, fold, decoy flag and row range.
struct Table {
    k: Vec<usize>,
    fold: Vec<u8>,
    decoy: Vec<bool>,
    start: Vec<usize>,
    rows: Vec<[f32; DIM]>,
}

impl Table {
    fn len(&self) -> usize {
        self.k.len()
    }

    fn range(&self, i: usize) -> std::ops::Range<usize> {
        self.start[i]..self.start.get(i + 1).copied().unwrap_or(self.rows.len())
    }

    /// The best row of nominee `i` under `score`, the first on ties.
    fn best(&self, i: usize, score: &[f64]) -> usize {
        let r = self.range(i);
        let mut b = r.start;
        for j in r {
            if score[j] > score[b] {
                b = j;
            }
        }
        b
    }
}

/// Target-decoy q-values of `(score, decoy)` pairs, in input order.
fn tdc_q(items: &[(f64, bool)]) -> Vec<f64> {
    let mut o: Vec<usize> = (0..items.len()).collect();
    o.sort_by(|&a, &b| items[b].0.total_cmp(&items[a].0));
    let (mut d, mut t) = (0f64, 0f64);
    let mut q = vec![0.0; items.len()];
    for &i in &o {
        if items[i].1 {
            d += 1.0;
        } else {
            t += 1.0;
        }
        q[i] = d / t.max(1.0);
    }
    let mut m = f64::INFINITY;
    for &i in o.iter().rev() {
        m = m.min(q[i]);
        q[i] = m;
    }
    q
}

fn scores(rows: &[[f32; DIM]], w: &[f64]) -> Vec<f64> {
    rows.par_iter()
        .map(|x| x.iter().zip(w).map(|(a, b)| f64::from(*a) * b).sum())
        .collect()
}

/// Fisher direction of positives `pos` over negatives `neg` (row indices).
fn fit(rows: &[[f32; DIM]], pos: &[usize], neg: &[usize]) -> Option<Vec<f64>> {
    let part = |idx: &[usize], positive: bool| {
        idx.par_chunks(4096)
            .map(|c| {
                let mut m = peaks::Moments::new(DIM);
                for &j in c {
                    let x: Vec<f64> = rows[j].iter().map(|v| f64::from(*v)).collect();
                    m.push(positive, &x);
                }
                m
            })
            .reduce(|| peaks::Moments::new(DIM), |mut a, b| {
                a.add(&b);
                a
            })
    };
    let mut m = part(pos, true);
    m.add(&part(neg, false));
    m.fit(MIN_ROWS)
}

/// The chosen candidate (index into [`candidates`]) of each fitted nominee, keyed by its
/// `refs` index; `None`, logged, when a fold's fit fails (the run keeps the apex).
#[allow(clippy::too_many_arguments)]
pub(super) fn choose(
    run: usize,
    wins: &[(&Vec<u32>, Window)],
    by_win: &[Vec<usize>],
    refs: &[&Nominee],
    rt_cal: &[f64],
    shift: f64,
    terms: &[(f64, f64); TOP_IONS],
    floor: f64,
    ms1: Option<&Ms1RunIndex>,
) -> Option<HashMap<usize, usize>> {
    let parts: Vec<Vec<(usize, Vec<[f32; DIM]>)>> = by_win
        .par_iter()
        .enumerate()
        .map(|(w, ks)| {
            let (scans, win) = &wins[w];
            ks.iter()
                .filter(|&&k| !refs[k].xfer)
                .map(|&k| {
                    let n = refs[k];
                    let t = trace(win, n, rt_cal[k], shift);
                    let lc = presence_llr(n, &t, terms);
                    let cs0 = presence_apex(&lc);
                    let rows = candidates(&t, n.ions.len(), cs0, peaks::MAX_PEAKS)
                        .iter()
                        .map(|c| {
                            let mut g = features_at(win, scans, n, &t, terms, rt_cal[k], &lc, c, floor);
                            if let Some(m1) = ms1 {
                                let rt_star = f64::from(g.vals[col_ix("p2_rtstar")]);
                                let m = ms1_columns(m1, n, rt_star, &g.tt, &g.tr_full);
                                for (name, v) in ["p2_ms1_log", "p2_ms1_iso", "p2_ms1_off", "p2_ms1_corr"].iter().zip(m) {
                                    g.vals[col_ix(name)] = v as f32;
                                }
                            }
                            row(&g.vals)
                        })
                        .collect();
                    (k, rows)
                })
                .collect()
        })
        .collect();
    let mut tb = Table { k: Vec::new(), fold: Vec::new(), decoy: Vec::new(), start: Vec::new(), rows: Vec::new() };
    for (k, rows) in parts.into_iter().flatten() {
        tb.k.push(k);
        tb.fold.push(fold(&refs[k].seq) as u8);
        tb.decoy.push(refs[k].decoy);
        tb.start.push(tb.rows.len());
        tb.rows.extend(rows);
    }
    standardise(&mut tb);
    let init = scores(&tb.rows, &{
        let mut w = vec![0.0; DIM];
        w[row_ix("p2_llr")] = 1.0;
        w
    });
    let mut choice = HashMap::with_capacity(tb.len());
    let mut moved = 0usize;
    let mut log = Vec::new();
    for f in 0..FOLDS as u8 {
        let train: Vec<usize> = (0..tb.len()).filter(|&i| tb.fold[i] != f).collect();
        let mut s = init.clone();
        let (mut n_pos, mut n_neg) = (0, 0);
        for _ in 0..ITERS {
            let best: Vec<usize> = train.par_iter().map(|&i| tb.best(i, &s)).collect();
            let items: Vec<(f64, bool)> = train.iter().zip(&best).map(|(&i, &b)| (s[b], tb.decoy[i])).collect();
            let q = tdc_q(&items);
            let pos: Vec<usize> = (0..train.len()).filter(|&j| !items[j].1 && q[j] <= Q).map(|j| best[j]).collect();
            let neg: Vec<usize> = (0..train.len()).filter(|&j| items[j].1).map(|j| best[j]).collect();
            (n_pos, n_neg) = (pos.len(), neg.len());
            match fit(&tb.rows, &pos, &neg) {
                Some(w) => s = scores(&tb.rows, &w),
                None => {
                    log::info!(
                        target: "dia",
                        "pass 2 peak choice, run {run}: fold {f} not fitted ({n_pos} positives, {n_neg} negatives); the presence-LLR apex stays"
                    );
                    return None;
                }
            }
        }
        for i in (0..tb.len()).filter(|&i| tb.fold[i] == f) {
            let b = tb.best(i, &s) - tb.start[i];
            moved += usize::from(b != 0);
            choice.insert(tb.k[i], b);
        }
        log.push(format!("{n_pos}/{n_neg}"));
    }
    log::info!(
        target: "dia",
        "pass 2 peak choice, run {run}: folds {} positives/negatives, {moved} of {} nominees keep another candidate than the presence-LLR apex ({} candidates)",
        log.join(", "),
        tb.len(),
        tb.rows.len()
    );
    Some(choice)
}

/// Centres and scales every column by the decoy candidates' mean and standard deviation.
fn standardise(tb: &mut Table) {
    let (mut n, mut s, mut ss) = (0f64, [0f64; DIM], [0f64; DIM]);
    for i in (0..tb.len()).filter(|&i| tb.decoy[i]) {
        for j in tb.range(i) {
            n += 1.0;
            for (c, v) in tb.rows[j].iter().enumerate() {
                s[c] += f64::from(*v);
                ss[c] += f64::from(*v) * f64::from(*v);
            }
        }
    }
    if n < 2.0 {
        return;
    }
    let mu: Vec<f64> = s.iter().map(|v| v / n).collect();
    let sd: Vec<f64> = ss.iter().zip(&mu).map(|(v, m)| (v / n - m * m).max(0.0).sqrt() + 1e-9).collect();
    tb.rows.par_iter_mut().for_each(|x| {
        for (c, v) in x.iter_mut().enumerate() {
            *v = ((f64::from(*v) - mu[c]) / sd[c]) as f32;
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tdc_q_counts_decoys_over_targets_and_is_monotone() {
        let items = [(5.0, false), (4.0, false), (3.0, true), (2.0, false), (1.0, true)];
        let q = tdc_q(&items);
        assert_eq!(q, vec![0.0, 0.0, 1.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0]);
    }

    #[test]
    fn row_keeps_the_scored_columns_and_adds_the_rt_error_terms() {
        let mut vals = [0f32; COLUMNS.len()];
        vals[col_ix("p2_llr")] = 2.0;
        vals[col_ix("p2_rterr")] = -0.5;
        vals[col_ix("p2_rtstar")] = 30.0;
        vals[col_ix("mt_coel")] = f32::NAN;
        let x = row(&vals);
        assert_eq!(x[row_ix("p2_llr")], 2.0);
        assert_eq!(x[row_ix("p2_rterr")], -0.5);
        assert_eq!(x[row_ix("mt_coel")], 0.0);
        assert_eq!(x[DIM - 2], 0.5);
        assert_eq!(x[DIM - 1], 0.25);
        assert!(!x.contains(&30.0));
    }

    #[test]
    fn a_target_and_its_reversed_decoy_share_a_fold() {
        assert_eq!(fold("PEPTIDEK"), fold("KEDITPEP"));
        assert!(fold("PEPTIDEK") < FOLDS);
    }
}
