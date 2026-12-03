//! Fragment x MS1 mix of a study's quantities (the `quantity` column), see the parent module doc.
//!
//! A precursor's quantity becomes `fragment^(1-w) x MS1^w`, with the weight `w` inferred from
//! the study for the precursor's intensity stratum; precursors without an MS1 quantity in every
//! reported run keep the fragment quantity.
//!
//! Over the precursors with both quantities in every run (log2, each run centred on its median
//! over them), each value's deviation from the precursor's mean holds signal and noise. The
//! noise comes from replicate pairs found without labels: each run with the run whose fragment
//! deviations correlate best with its own. Per stratum, with the fragment and MS1 noise
//! variances `vF`, `vM`, their noise covariance `c`, the signal variances and covariance `S_FF`,
//! `S_MM`, `S_FM` (total less `(n-1)/n` noise over `n` runs), MS1's scale against the fragment
//! `r = S_FM / S_FF` and the MS1 signal the fragment does not explain `vE = S_MM - S_FM^2 / S_FF`:
//!
//! `w = q (vF - c) / (q (vF + vM - 2c) + (r - 1)^2 S_FF + vE)`, `q = (n-1)/n`, within [0, 1].
//!
//! The strata are [`STRATA`] equal-count bins of the precursor's lowest centred log2 fragment
//! over its runs: MS1's compression against the fragment grows as the signal falls, and a
//! ratio is compressed by the level of its low end. From the lowest stratum up, a stratum
//! where MS1 is compressed (`r < 1`) keeps the fragment, up to the first stratum that is not:
//! compression is a bias on every changed precursor that the variance terms undercount.

use std::collections::BTreeMap;

use output::dia::quantities::DiaQuantRow;

/// Equal-count intensity strata the weight is inferred in.
const STRATA: usize = 5;
/// Precursors with both quantities in every run that each stratum needs; with fewer the
/// study keeps the fragment quantity.
const MIN_PRECURSORS_PER_STRATUM: usize = 50;

/// One stratum's variance terms (module doc).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Terms {
    pub(super) r: f64,
    pub(super) w: f64,
}

/// Summary of a study's mix, for the log and tests.
#[derive(Debug, PartialEq)]
pub(super) struct Mix {
    pub(super) pairs: usize,
    pub(super) precursors: usize,
    /// Per stratum: its terms and the weight used (0 when gated).
    pub(super) strata: Vec<(Terms, f64)>,
    pub(super) mixed_rows: usize,
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// Linear-interpolation quantile of sorted values.
fn quantile(sorted: &[f64], p: f64) -> f64 {
    let pos = p * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo as f64)
}

/// Pearson correlation of two columns.
fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        sab += (x - ma) * (y - mb);
        saa += (x - ma) * (x - ma);
        sbb += (y - mb) * (y - mb);
    }
    sab / (saa * sbb).sqrt()
}

/// Replicate pairs without labels: each run with the run whose fragment deviations (`f`,
/// precursor-major, `n_runs` per precursor) correlate best with its own, each pair once.
pub(super) fn nearest_pairs(f: &[Vec<f64>], n_runs: usize) -> Vec<(usize, usize)> {
    let cols: Vec<Vec<f64>> = (0..n_runs)
        .map(|r| {
            f.iter()
                .map(|row| row[r] - row.iter().sum::<f64>() / n_runs as f64)
                .collect()
        })
        .collect();
    let mut pairs = std::collections::BTreeSet::new();
    for r in 0..n_runs {
        let best = (0..n_runs)
            .filter(|&o| o != r)
            .max_by(|&a, &b| pearson(&cols[r], &cols[a]).total_cmp(&pearson(&cols[r], &cols[b])).then(b.cmp(&a)));
        if let Some(o) = best {
            pairs.insert((r.min(o), r.max(o)));
        }
    }
    pairs.into_iter().collect()
}

/// The stratum's terms from its precursors' centred log2 fragment `f` and MS1 `m` values.
pub(super) fn infer(f: &[&Vec<f64>], m: &[&Vec<f64>], pairs: &[(usize, usize)], n_runs: usize) -> Terms {
    let (mut nf, mut nm, mut nc) = (0.0, 0.0, 0.0);
    for &(a, b) in pairs {
        for (x, y) in f.iter().zip(m) {
            let (df, dm) = ((x[a] - x[b]) / 2.0, (y[a] - y[b]) / 2.0);
            nf += 2.0 * df * df;
            nm += 2.0 * dm * dm;
            nc += 2.0 * df * dm;
        }
    }
    let k = (pairs.len() * f.len()) as f64;
    let (vf, vm, c) = (nf / k, nm / k, nc / k);
    let (mut tf, mut tm, mut tc) = (0.0, 0.0, 0.0);
    for (x, y) in f.iter().zip(m) {
        let (mx, my) = (x.iter().sum::<f64>() / n_runs as f64, y.iter().sum::<f64>() / n_runs as f64);
        for r in 0..n_runs {
            let (df, dm) = (x[r] - mx, y[r] - my);
            tf += df * df;
            tm += dm * dm;
            tc += df * dm;
        }
    }
    let cells = (f.len() * n_runs) as f64;
    let q = (n_runs - 1) as f64 / n_runs as f64;
    let sff = tf / cells - q * vf;
    let smm = tm / cells - q * vm;
    let sfm = tc / cells - q * c;
    let r = sfm / sff;
    let ve = smm - sfm * sfm / sff;
    let w = q * (vf - c) / (q * (vf + vm - 2.0 * c) + (r - 1.0).powi(2) * sff + ve);
    Terms { r, w: if w.is_finite() { w.clamp(0.0, 1.0) } else { 0.0 } }
}

/// Mixes MS1 into `quantity` of `rows` (module doc); `stems` are the study's runs. Returns
/// `None` when the study has too few runs or precursors to infer the weights (the fragment
/// quantity stays).
pub(super) fn mix(rows: &mut [DiaQuantRow], stems: &[String]) -> Option<Mix> {
    let run_of: BTreeMap<&str, usize> = stems.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let mut by_key: BTreeMap<(String, u8), Vec<usize>> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        if run_of.contains_key(r.filename.as_str()) {
            by_key.entry((r.peptide.clone(), r.charge)).or_default().push(i);
        }
    }
    let present: std::collections::BTreeSet<usize> = rows
        .iter()
        .filter_map(|r| run_of.get(r.filename.as_str()).copied())
        .collect();
    let runs: Vec<usize> = present.into_iter().collect();
    let n_runs = runs.len();
    if n_runs < 2 {
        return None;
    }
    let col: BTreeMap<usize, usize> = runs.iter().enumerate().map(|(c, &r)| (r, c)).collect();
    let pos = |v: Option<f64>| v.filter(|x| *x > 0.0 && x.is_finite()).map(f64::log2);
    let mut f_raw: Vec<Vec<f64>> = Vec::new();
    let mut m_raw: Vec<Vec<f64>> = Vec::new();
    for idx in by_key.values() {
        let mut fv = vec![f64::NAN; n_runs];
        let mut mv = vec![f64::NAN; n_runs];
        for &i in idx {
            let c = col[&run_of[rows[i].filename.as_str()]];
            if let (Some(f), Some(m)) = (pos(rows[i].quantity), pos(rows[i].quantity_ms1)) {
                fv[c] = f;
                mv[c] = m;
            }
        }
        if fv.iter().all(|x| x.is_finite()) {
            f_raw.push(fv);
            m_raw.push(mv);
        }
    }
    if f_raw.len() < STRATA * MIN_PRECURSORS_PER_STRATUM {
        log::info!(
            target: "dia",
            "quantities: fragment quantity only ({} precursors with a fragment and an MS1 quantity \
             in all {n_runs} runs, {} needed to infer the MS1 weights)",
            f_raw.len(),
            STRATA * MIN_PRECURSORS_PER_STRATUM
        );
        return None;
    }
    let f_med: Vec<f64> = (0..n_runs).map(|c| median(f_raw.iter().map(|v| v[c]).collect())).collect();
    let m_med: Vec<f64> = (0..n_runs).map(|c| median(m_raw.iter().map(|v| v[c]).collect())).collect();
    let f: Vec<Vec<f64>> = f_raw.iter().map(|v| v.iter().zip(&f_med).map(|(x, d)| x - d).collect()).collect();
    let m: Vec<Vec<f64>> = m_raw.iter().map(|v| v.iter().zip(&m_med).map(|(x, d)| x - d).collect()).collect();
    let pairs = nearest_pairs(&f, n_runs);
    let low: Vec<f64> = f.iter().map(|v| v.iter().copied().fold(f64::INFINITY, f64::min)).collect();
    let mut sorted = low.clone();
    sorted.sort_by(f64::total_cmp);
    let edges: Vec<f64> = (1..STRATA).map(|k| quantile(&sorted, k as f64 / STRATA as f64)).collect();
    let stratum = |v: f64| edges.iter().filter(|&&e| e < v).count();
    let mut strata = Vec::with_capacity(STRATA);
    let mut gating = true;
    for k in 0..STRATA {
        let sel: Vec<usize> = (0..f.len()).filter(|&i| stratum(low[i]) == k).collect();
        let fs: Vec<&Vec<f64>> = sel.iter().map(|&i| &f[i]).collect();
        let ms: Vec<&Vec<f64>> = sel.iter().map(|&i| &m[i]).collect();
        let t = infer(&fs, &ms, &pairs, n_runs);
        let compressed = !t.r.is_finite() || t.r < 1.0;
        gating = gating && compressed;
        strata.push((t, if gating { 0.0 } else { t.w }));
    }
    let mut mixed_rows = 0;
    for idx in by_key.values() {
        let has: Vec<usize> = idx.iter().copied().filter(|&i| pos(rows[i].quantity).is_some()).collect();
        if has.is_empty() || has.iter().any(|&i| pos(rows[i].quantity_ms1).is_none()) {
            continue;
        }
        let lowest = has
            .iter()
            .map(|&i| pos(rows[i].quantity).unwrap_or(f64::NAN) - f_med[col[&run_of[rows[i].filename.as_str()]]])
            .fold(f64::INFINITY, f64::min);
        let w = strata[stratum(lowest)].1;
        if w <= 0.0 {
            continue;
        }
        for &i in &has {
            if let (Some(fq), Some(mq)) = (rows[i].quantity, rows[i].quantity_ms1) {
                rows[i].quantity = Some(fq.powf(1.0 - w) * mq.powf(w));
                mixed_rows += 1;
            }
        }
    }
    Some(Mix { pairs: pairs.len(), precursors: f.len(), strata, mixed_rows })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dia::study::tests::qrow;

    /// A two-condition study (3 + 3 runs) of `n` precursors, half of them 4-fold up in B; MS1
    /// follows the fragment's change times `ms1_scale`, with `ms1_noise` against the fragment's
    /// 0.15 (log2 SD-like spread).
    fn study(n: usize, ms1_scale: f64, ms1_noise: f64) -> (Vec<DiaQuantRow>, Vec<String>) {
        let stems: Vec<String> = ["A1", "A2", "A3", "B1", "B2", "B3"].iter().map(|s| s.to_string()).collect();
        let mut state = 11u64;
        let mut unit = move || {
            let mut s = 0.0;
            for _ in 0..3 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                s += (state >> 33) as f64 / f64::from(1u32 << 31) - 0.5;
            }
            s
        };
        let mut rows = Vec::new();
        for p in 0..n {
            let level = 10.0 + 10.0 * p as f64 / n as f64;
            let change = if p % 2 == 0 { 2.0 } else { 0.0 };
            for (r, s) in stems.iter().enumerate() {
                let b = if r >= 3 { change } else { 0.0 };
                let mut row = qrow(s, &format!("P{p}"), (level + b + 0.3 * unit()).exp2());
                row.quantity_ms1 = Some((level + ms1_scale * b + 2.0 * ms1_noise * unit()).exp2());
                rows.push(row);
            }
        }
        (rows, stems)
    }

    #[test]
    fn a_less_noisy_ms1_that_is_not_compressed_is_mixed_in_every_stratum() {
        let (mut rows, stems) = study(600, 1.05, 0.1);
        let before: Vec<Option<f64>> = rows.iter().map(|r| r.quantity).collect();
        let m = mix(&mut rows, &stems).expect("enough precursors");
        assert!(m.pairs >= 2 && m.pairs <= 6, "{m:?}");
        assert!(m.strata.iter().all(|(_, w)| *w > 0.5), "{m:?}");
        assert_eq!(m.mixed_rows, rows.len());
        assert!(rows.iter().zip(&before).all(|(r, b)| r.quantity != *b && r.quantity.is_some_and(|v| v > 0.0)));
    }

    #[test]
    fn nearest_pairs_are_replicates_of_one_condition() {
        let (rows, stems) = study(600, 1.0, 0.1);
        let mut f = vec![vec![0.0; 6]; 600];
        for r in &rows {
            let p: usize = r.peptide[1..].parse().unwrap();
            let run = stems.iter().position(|s| *s == r.filename).unwrap();
            f[p][run] = r.quantity.unwrap().log2();
        }
        let pairs = nearest_pairs(&f, 6);
        assert!(pairs.iter().all(|&(a, b)| (a < 3) == (b < 3)), "{pairs:?}");
    }

    #[test]
    fn a_compressed_ms1_is_gated_from_the_lowest_stratum_up() {
        let (mut rows, stems) = study(600, 0.5, 0.1);
        let before: Vec<Option<f64>> = rows.iter().map(|r| r.quantity).collect();
        let m = mix(&mut rows, &stems).expect("enough precursors");
        assert!(m.strata.iter().all(|(t, w)| t.r < 1.0 && *w == 0.0), "{m:?}");
        assert_eq!(m.mixed_rows, 0);
        assert!(rows.iter().zip(&before).all(|(r, b)| r.quantity == *b));
    }

    #[test]
    fn a_precursor_without_ms1_in_one_run_keeps_its_fragment_quantity() {
        let (mut rows, stems) = study(600, 1.05, 0.1);
        rows[0].quantity_ms1 = None;
        let before: Vec<Option<f64>> = rows.iter().map(|r| r.quantity).collect();
        mix(&mut rows, &stems).expect("enough precursors");
        assert!((0..6).all(|i| rows[i].quantity == before[i]));
        assert!(rows.iter().zip(&before).skip(6).any(|(r, b)| r.quantity != *b));
    }

    #[test]
    fn too_few_precursors_keep_the_fragment_quantity() {
        let (mut rows, stems) = study(STRATA * MIN_PRECURSORS_PER_STRATUM - 1, 1.0, 0.1);
        let before: Vec<Option<f64>> = rows.iter().map(|r| r.quantity).collect();
        assert_eq!(mix(&mut rows, &stems), None);
        assert!(rows.iter().zip(&before).all(|(r, b)| r.quantity == *b));
    }
}
