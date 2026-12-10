//! EXPERIMENT (do not merge): candidate elution peaks of a nominee's trace, matched-filter
//! columns at a cycle, and a per-run linear selector that keeps one candidate per nominee.
//!
//! The peak picker and the matched-filter block follow OpenDIA (OpenMS, `src/topp/OpenDIA`,
//! `pickXicPeaks` and `matchedFilterFeatures`): peaks are found on the smoothed sum of the
//! fragment traces, merged across shallow valleys and ranked by leave-one-out co-elution; each
//! fragment's signal at a cycle is a robust z against its own trace outside the peak. Where
//! OpenDIA adds 1 + sqrt(median) to the robust spread (summed ion counts), this module adds the
//! run's chance-peak intensity, the median intensity of the peaks its decoys' traces meet.

use model::stats::MAD_TO_SD;

use super::TOP_IONS;
#[cfg(test)]
use super::CYCLES;

/// Matched-filter columns, appended to the pass-2 columns.
pub(crate) const MT_COLUMNS: [&str; 10] = [
    "mt_z_med", "mt_z_trim", "mt_n_z2", "mt_n_z3", "mt_loo_med", "mt_loo_n", "mt_cos", "mt_dom",
    "mt_llr", "mt_coel",
];

/// Consensus peaks offered to the selector besides the presence-LLR apex (OpenDIA keeps 5
/// peaks per precursor; the apex takes one of the places).
pub(crate) const MAX_PEAKS: usize = 4;
/// A maximum merges into its neighbour while the valley between them stays above this share
/// of the lower maximum.
const MERGE_VALLEY: f64 = 0.5;
/// A peak side ends at a rise or below this share of the apex.
const BOUNDARY_SHARE: f64 = 0.05;
/// Cycles each side of the apex that the co-elution and leave-one-out correlations cover at
/// least.
const CORE_HALF: usize = 2;
/// Leave-one-out correlation above which a fragment counts in `mt_loo_n`.
const LOO_MIN: f64 = 0.5;
/// Robust z thresholds of `mt_n_z2` and `mt_n_z3`.
const Z2: f64 = 2.0;
const Z3: f64 = 3.0;
/// Background cycles a robust z needs before it falls back to the cycles beyond apex ± 3.
const BACKGROUND_MIN: usize = 3;
const FALLBACK_LEFT: usize = 3;
const FALLBACK_RIGHT: usize = 4;

/// One consensus peak of a trace: apex cycle, inclusive bounds and summed co-elution.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Peak {
    pub(crate) apex: usize,
    pub(crate) lo: usize,
    pub(crate) hi: usize,
    pub(crate) coel: f64,
}

fn pearson0(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut s, mut sa, mut sb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        s += (x - ma) * (y - mb);
        sa += (x - ma) * (x - ma);
        sb += (y - mb) * (y - mb);
    }
    if sa <= 0.0 || sb <= 0.0 {
        0.0
    } else {
        s / (sa * sb).sqrt()
    }
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let m = v.len() / 2;
    if v.len() % 2 == 1 {
        v[m]
    } else {
        0.5 * (v[m - 1] + v[m])
    }
}

fn slog(x: f64) -> f64 {
    x.signum() * x.abs().ln_1p()
}

fn value(x: &[[f32; TOP_IONS]], valid: &[bool], k: usize, j: usize) -> f64 {
    if valid[k] {
        f64::from(x[k][j])
    } else {
        0.0
    }
}

/// Smoothed ([1 2 1] / 4, zero padded) sum of the first `nj` ion traces.
fn consensus(x: &[[f32; TOP_IONS]], valid: &[bool], nj: usize) -> Vec<f64> {
    let len = x.len();
    let s: Vec<f64> = (0..len).map(|k| (0..nj).map(|j| value(x, valid, k, j)).sum()).collect();
    (0..len)
        .map(|k| {
            let l = if k > 0 { s[k - 1] } else { 0.0 };
            let r = if k + 1 < len { s[k + 1] } else { 0.0 };
            0.25 * l + 0.5 * s[k] + 0.25 * r
        })
        .collect()
}

/// Sum over the first `nj` ions of the Pearson correlation, clipped at 0, of each ion's trace
/// with the summed trace of the other ions over `lo..=hi`.
pub(crate) fn coelution(x: &[[f32; TOP_IONS]], valid: &[bool], nj: usize, lo: usize, hi: usize) -> f64 {
    let span: Vec<usize> = (lo..=hi.min(x.len() - 1)).collect();
    let tot: Vec<f64> = span.iter().map(|&k| (0..nj).map(|j| value(x, valid, k, j)).sum()).collect();
    (0..nj)
        .map(|j| {
            let own: Vec<f64> = span.iter().map(|&k| value(x, valid, k, j)).collect();
            let rest: Vec<f64> = own.iter().zip(&tot).map(|(o, t)| t - o).collect();
            pearson0(&own, &rest).max(0.0)
        })
        .sum()
}

/// Region of the co-elution of a peak: its bounds, widened to the apex ± [`CORE_HALF`].
pub(crate) fn core(apex: usize, lo: usize, hi: usize, len: usize) -> (usize, usize) {
    (lo.min(apex.saturating_sub(CORE_HALF)), hi.max((apex + CORE_HALF).min(len - 1)))
}

/// Every consensus peak of the first `nj` ion traces, best co-elution first (then the higher
/// smoothed apex, then the earlier apex).
pub(crate) fn peaks(x: &[[f32; TOP_IONS]], valid: &[bool], nj: usize) -> Vec<Peak> {
    let len = x.len();
    if len == 0 || nj == 0 {
        return Vec::new();
    }
    let sm = consensus(x, valid, nj);
    let mut maxima: Vec<usize> = (0..len)
        .filter(|&k| {
            sm[k] > 0.0 && (k == 0 || sm[k] > sm[k - 1]) && (k + 1 == len || sm[k] >= sm[k + 1])
        })
        .collect();
    loop {
        let merge = (0..maxima.len().saturating_sub(1)).find(|&i| {
            let (a, b) = (maxima[i], maxima[i + 1]);
            let valley = sm[a..=b].iter().copied().fold(f64::INFINITY, f64::min);
            valley > MERGE_VALLEY * sm[a].min(sm[b])
        });
        let Some(i) = merge else { break };
        let (a, b) = (maxima[i], maxima[i + 1]);
        maxima.remove(if sm[b] > sm[a] { i } else { i + 1 });
    }
    let mut out: Vec<Peak> = maxima
        .into_iter()
        .map(|apex| {
            let floor = BOUNDARY_SHARE * sm[apex];
            let mut lo = apex;
            while lo > 0 && sm[lo - 1] > floor && sm[lo - 1] <= sm[lo] {
                lo -= 1;
            }
            let mut hi = apex;
            while hi + 1 < len && sm[hi + 1] > floor && sm[hi + 1] <= sm[hi] {
                hi += 1;
            }
            let (a, b) = core(apex, lo, hi, len);
            Peak {
                apex,
                lo,
                hi,
                coel: coelution(x, valid, nj, a, b),
            }
        })
        .collect();
    out.sort_by(|p, q| {
        q.coel
            .total_cmp(&p.coel)
            .then(sm[q.apex].total_cmp(&sm[p.apex]))
            .then(p.apex.cmp(&q.apex))
    });
    out
}

/// Robust z of the 3-cycle box sum of `s` at `c` against the box sums outside `a..b` (one
/// more cycle each side); with fewer than [`BACKGROUND_MIN`] there, against those beyond
/// `c - 3` and `c + 4`. `floor` is added to the robust spread; 0 without background.
pub(crate) fn robust_z(s: &[f64], c: usize, a: usize, b: usize, floor: f64) -> f64 {
    let len = s.len();
    let bx: Vec<f64> = (0..len)
        .map(|k| {
            (if k > 0 { s[k - 1] } else { 0.0 }) + s[k] + (if k + 1 < len { s[k + 1] } else { 0.0 })
        })
        .collect();
    let collect = |l: usize, r: usize| -> Vec<f64> {
        (0..l.min(len)).chain(r.min(len)..len).map(|k| bx[k]).collect()
    };
    let mut bg = collect(a.saturating_sub(1), b + 1);
    if bg.len() < BACKGROUND_MIN {
        bg = collect(c.saturating_sub(FALLBACK_LEFT), c + FALLBACK_RIGHT);
    }
    if bg.is_empty() {
        return 0.0;
    }
    let med = median(&mut bg);
    for v in bg.iter_mut() {
        *v = (*v - med).abs();
    }
    let mad = median(&mut bg);
    (bx[c] - med) / (MAD_TO_SD * mad + floor)
}

/// Matched-filter columns ([`MT_COLUMNS`]) at cycle `c` of the first `nj` ion traces, with
/// peak bounds `a..b` (exclusive end), the peak's summed co-elution `coel`, the ions'
/// predicted intensities `pred` and the run's chance-peak intensity `floor`. Zeros with fewer
/// than two ions.
#[allow(clippy::too_many_arguments)]
pub(crate) fn mt_features(
    x: &[[f32; TOP_IONS]],
    valid: &[bool],
    nj: usize,
    pred: &[f32],
    c: usize,
    (a, b): (usize, usize),
    coel: f64,
    floor: f64,
) -> [f64; MT_COLUMNS.len()] {
    let mut f = [0.0; MT_COLUMNS.len()];
    let len = x.len();
    if nj < 2 || c >= len {
        return f;
    }
    let mut lw: Vec<f64> = (0..nj).map(|j| f64::from(pred[j]).max(0.0).sqrt()).collect();
    let l2: f64 = lw.iter().map(|v| v * v).sum::<f64>().sqrt();
    if l2 > 0.0 {
        for v in lw.iter_mut() {
            *v /= l2;
        }
    }
    let traces: Vec<Vec<f64>> = (0..nj).map(|j| (0..len).map(|k| value(x, valid, k, j)).collect()).collect();
    let z: Vec<f64> = traces.iter().map(|s| robust_z(s, c, a, b, floor)).collect();
    f[0] = slog(median(&mut z.clone()));
    {
        let mut sorted = z.clone();
        sorted.sort_by(f64::total_cmp);
        f[1] = slog(sorted[..nj - 1].iter().sum::<f64>() / (nj - 1) as f64);
    }
    f[2] = z.iter().filter(|&&v| v >= Z2).count() as f64;
    f[3] = z.iter().filter(|&&v| v >= Z3).count() as f64;
    f[8] = slog(z.iter().zip(&lw).map(|(zk, w)| w * zk.max(0.0).ln_1p()).sum());
    let lo = c.saturating_sub(CORE_HALF);
    let hi = (c + CORE_HALF).min(len - 1);
    let mut corrs: Vec<f64> = (0..nj)
        .map(|j| {
            let own: Vec<f64> = (lo..=hi).map(|k| traces[j][k]).collect();
            let rest: Vec<f64> = (lo..=hi)
                .map(|k| (0..nj).filter(|&i| i != j).map(|i| traces[i][k]).sum())
                .collect();
            pearson0(&own, &rest)
        })
        .collect();
    f[5] = corrs.iter().filter(|&&r| r > LOO_MIN).count() as f64;
    f[4] = median(&mut corrs);
    let (mut dot, mut vv, mut vs, mut vmax) = (0.0, 0.0, 0.0, 0usize);
    for k in 0..nj {
        let v = traces[k][c];
        dot += v * lw[k];
        vv += v * v;
        vs += v;
        if v > traces[vmax][c] {
            vmax = k;
        }
    }
    if vv > 0.0 && l2 > 0.0 {
        f[6] = dot / vv.sqrt();
    }
    let share = lw[vmax] * lw[vmax];
    if vs > 0.0 && share > 0.0 {
        let ratio = (traces[vmax][c] / vs) / share;
        if ratio > 0.0 {
            f[7] = ratio.ln();
        }
    }
    f[9] = coel / nj as f64;
    f
}

/// Log10 histogram of chance-peak intensities: the median gives a run's `floor`.
#[derive(Clone)]
pub(crate) struct NoiseHist {
    bins: Vec<u64>,
}

const HIST_LOG_MIN: f64 = -3.0;
const HIST_LOG_MAX: f64 = 12.0;
const HIST_BINS: usize = 1500;

impl Default for NoiseHist {
    fn default() -> Self {
        NoiseHist {
            bins: vec![0; HIST_BINS],
        }
    }
}

impl NoiseHist {
    pub(crate) fn push(&mut self, v: f32) {
        if v.is_nan() || v <= 0.0 {
            return;
        }
        let l = f64::from(v).log10();
        let b = ((l - HIST_LOG_MIN) / (HIST_LOG_MAX - HIST_LOG_MIN) * HIST_BINS as f64).floor();
        self.bins[(b.max(0.0) as usize).min(HIST_BINS - 1)] += 1;
    }

    pub(crate) fn add(&mut self, o: &NoiseHist) {
        for (a, b) in self.bins.iter_mut().zip(&o.bins) {
            *a += b;
        }
    }

    pub(crate) fn count(&self) -> u64 {
        self.bins.iter().sum()
    }

    /// Median intensity (bin centre); `None` when empty.
    pub(crate) fn median(&self) -> Option<f64> {
        let n = self.count();
        if n == 0 {
            return None;
        }
        let mut acc = 0u64;
        for (i, &c) in self.bins.iter().enumerate() {
            acc += c;
            if 2 * acc >= n {
                let l = HIST_LOG_MIN + (i as f64 + 0.5) / HIST_BINS as f64 * (HIST_LOG_MAX - HIST_LOG_MIN);
                return Some(10f64.powf(l));
            }
        }
        None
    }
}

/// Fold (0 or 1) of a precursor for the selector's cross-fit: from its residue composition, so
/// a target and its decoy (a permutation of it) share a fold.
pub(crate) fn fold_of(seq: &str) -> usize {
    (composition_hash(seq) & 1) as usize
}

/// A 64-bit hash of a sequence's residue composition (its sorted residues).
pub(crate) fn composition_hash(seq: &str) -> u64 {
    let mut b: Vec<u8> = seq.bytes().collect();
    b.sort_unstable();
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in b {
        h ^= u64::from(v);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
    h ^= h >> 31;
    h
}

/// Class moments of one fold for the selector's linear discriminant.
#[derive(Clone, Debug)]
pub(crate) struct Moments {
    pub(crate) n: [f64; 2],
    s: [Vec<f64>; 2],
    ss: [Vec<f64>; 2],
    d: usize,
}

impl Moments {
    pub(crate) fn new(d: usize) -> Self {
        Moments {
            n: [0.0; 2],
            s: [vec![0.0; d], vec![0.0; d]],
            ss: [vec![0.0; d * d], vec![0.0; d * d]],
            d,
        }
    }

    /// Adds one row of class `positive`.
    pub(crate) fn push(&mut self, positive: bool, x: &[f64]) {
        let c = usize::from(positive);
        self.n[c] += 1.0;
        for i in 0..self.d {
            self.s[c][i] += x[i];
            for j in 0..self.d {
                self.ss[c][i * self.d + j] += x[i] * x[j];
            }
        }
    }

    pub(crate) fn add(&mut self, o: &Moments) {
        for c in 0..2 {
            self.n[c] += o.n[c];
            for (a, b) in self.s[c].iter_mut().zip(&o.s[c]) {
                *a += b;
            }
            for (a, b) in self.ss[c].iter_mut().zip(&o.ss[c]) {
                *a += b;
            }
        }
    }

    /// Fisher discriminant direction (positives over negatives) with a ridge of
    /// `RIDGE_SHARE` × the mean within-class variance; `None` with fewer than `min_pos`
    /// positives, fewer than `min_pos` negatives or a singular system.
    #[allow(clippy::needless_range_loop)]
    pub(crate) fn fit(&self, min_pos: f64) -> Option<Vec<f64>> {
        const RIDGE_SHARE: f64 = 1e-3;
        let d = self.d;
        if self.n[1] < min_pos || self.n[0] < min_pos {
            return None;
        }
        let mu: Vec<Vec<f64>> = (0..2).map(|c| self.s[c].iter().map(|v| v / self.n[c]).collect()).collect();
        let mut a = vec![vec![0.0; d]; d];
        for c in 0..2 {
            for i in 0..d {
                for j in 0..d {
                    a[i][j] += self.ss[c][i * d + j] - self.n[c] * mu[c][i] * mu[c][j];
                }
            }
        }
        let dof = (self.n[0] + self.n[1] - 2.0).max(1.0);
        let mean_var = (0..d).map(|i| a[i][i] / dof).sum::<f64>() / d as f64;
        if mean_var.is_nan() || mean_var <= 0.0 {
            return None;
        }
        for (i, row) in a.iter_mut().enumerate() {
            for v in row.iter_mut() {
                *v /= dof;
            }
            row[i] += RIDGE_SHARE * mean_var;
        }
        let rhs: Vec<f64> = (0..d).map(|i| mu[1][i] - mu[0][i]).collect();
        solve(a, rhs)
    }
}

/// Gaussian elimination with partial pivoting; `None` when singular or not finite.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].is_nan() || a[p][c].abs() <= 1e-12 {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..n {
            let f = a[r][c] / a[c][c];
            for k in c..n {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

#[cfg(test)]
#[path = "tests/peaks.rs"]
mod tests;
