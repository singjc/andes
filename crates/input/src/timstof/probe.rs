//! Probe, not product code: how much of a diaPASEF MS2 window is one ion per m/z peak?
//!
//! Run with `ANDES_PROBE_D=<run.d> cargo test -p input --release probe_ms2_components -- --ignored
//! --nocapture`. For a sample of (frame, window) spectra it splits every summed MS2 peak into its
//! mobility components with the reader's own MS1 splitter and reports how much summed intensity
//! sits in peaks that hold two or more components (different ions merged by the mobility sum).

use super::ms1::centroid_frame;
use super::*;

#[cfg(test)]
#[test]
#[ignore]
fn probe_ms2_components() {
    let Ok(path) = std::env::var("ANDES_PROBE_D") else {
        return;
    };
    let every: usize = std::env::var("ANDES_PROBE_EVERY")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(200);
    let src = Ms2Source::open(Path::new(&path)).expect("open");
    let windows: Vec<&PasefPrecursor> = src.precursors.iter().filter(|p| p.dia).collect();
    if let Some((sd, frames)) = src.ion_mobility_sd(&src.precursors) {
        let n =
            super::ms2::slice_dia_windows_by_width(src.precursors.clone(), 2.0 * sd, &src.im).len();
        eprintln!(
            "ion mobility sd {sd:.5} 1/K0 from {frames} MS1 frames; {n} slice spectra for {} windows ({:.1} a window)",
            windows.len(),
            n as f64 / windows.len().max(1) as f64
        );
    }
    eprintln!("windows {} sampled every {every}", windows.len());
    let (mut n, mut pts_sum) = (0usize, 0usize);
    let (mut summed_n, mut comp_n) = (0usize, 0usize);
    let (mut tot_int, mut comp_int, mut multi_int) = (0.0f64, 0.0f64, 0.0f64);
    let mut peaks_multi = 0usize;
    let mut per_peak_components: Vec<usize> = Vec::new();
    let mut spread: Vec<f64> = Vec::new();
    let conv = timsrust::readers::MetadataReader::new(Path::new(&path))
        .expect("metadata")
        .mz_converter;
    let band = |scans: &mut Vec<f64>, w: f64| {
        scans.sort_by(f64::total_cmp);
        let (mut n, mut end) = (0usize, f64::MIN);
        for &s in scans.iter() {
            if s > end {
                n += 1;
                end = s + w;
            }
        }
        n
    };
    let (mut ms1_ions, mut bands8, mut bands16, mut span_scans) = (0usize, 0usize, 0usize, 0usize);
    let (mut extents, mut sds): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    let mut ion_scans: Vec<Vec<f64>> = Vec::new();
    for p in windows.iter().step_by(every) {
        let s = p.selections[0];
        let Some(&pos) = src.positions.get(&s.frame_id) else {
            continue;
        };
        let Ok(frame) = src.frames.get(pos) else {
            continue;
        };
        let offs = &frame.scan_offsets;
        let end = s.scan_end.min(offs.len().saturating_sub(1));
        if s.scan_begin >= end {
            continue;
        }
        let (a, b) = (offs[s.scan_begin], offs[end]);
        let tof = &frame.tof_indices[a..b];
        let int = &frame.intensities[a..b];
        let sub: Vec<usize> = offs[s.scan_begin..=end].iter().map(|o| o - a).collect();
        let (summed, comps) = centroid_frame(&sub, tof, int, true);
        if let Some(parent) = p.parent.and_then(|id| src.positions.get(&id)) {
            if let Ok(f1) = src.frames.get(*parent) {
                let half = p.isolation_width / 2.0;
                let (tlo, thi) = (conv.invert(p.mz - half), conv.invert(p.mz + half));
                let o1 = &f1.scan_offsets;
                let e1 = s.scan_end.min(o1.len().saturating_sub(1));
                let mut t1 = Vec::new();
                let mut i1 = Vec::new();
                let mut off1 = vec![0usize];
                for sc in s.scan_begin..e1 {
                    for k in o1[sc]..o1[sc + 1] {
                        let t = f1.tof_indices[k] as f64;
                        if t >= tlo && t <= thi {
                            t1.push(f1.tof_indices[k]);
                            i1.push(f1.intensities[k]);
                        }
                    }
                    off1.push(t1.len());
                }
                let (_, c1) = centroid_frame(&off1, &t1, &i1, true);
                for c in &c1 {
                    extents.push((c.scans.1 - c.scans.0 + 1) as f64);
                    sds.push(c.scan_sd);
                }
                ion_scans.push(c1.iter().map(|c| c.scan).collect());
                let mut sc: Vec<f64> = c1.iter().map(|c| c.scan).collect();
                ms1_ions += sc.len();
                bands8 += band(&mut sc, 8.0);
                bands16 += band(&mut sc, 16.0);
                span_scans += e1 - s.scan_begin;
            }
        }
        n += 1;
        pts_sum += tof.len();
        summed_n += summed.len();
        comp_n += comps.len();
        let mut comps_sorted: Vec<(f64, f64, f64)> =
            comps.iter().map(|c| (c.tof, c.intensity, c.scan)).collect();
        comps_sorted.sort_by(|x, y| x.0.total_cmp(&y.0));
        for c in &comps_sorted {
            comp_int += c.1;
        }
        for pk in &summed {
            let t = pk.tof;
            tot_int += pk.intensity;
            let lo = comps_sorted.partition_point(|c| c.0 < t - 2.0);
            let hi = comps_sorted.partition_point(|c| c.0 <= t + 2.0);
            let k = hi - lo;
            per_peak_components.push(k);
            if k >= 2 {
                peaks_multi += 1;
                multi_int += pk.intensity;
                let scans: Vec<f64> = comps_sorted[lo..hi].iter().map(|c| c.2).collect();
                let mx = scans.iter().copied().fold(f64::MIN, f64::max);
                let mn = scans.iter().copied().fold(f64::MAX, f64::min);
                spread.push(mx - mn);
            }
        }
    }
    eprintln!(
        "MS1 ions in window/spectrum {:.1}; bands to cover them at 8 / 16 scans {:.1} / {:.1}; window span {:.0} scans",
        ms1_ions as f64 / n.max(1) as f64,
        bands8 as f64 / n.max(1) as f64,
        bands16 as f64 / n.max(1) as f64,
        span_scans as f64 / n.max(1) as f64
    );
    extents.sort_by(f64::total_cmp);
    sds.sort_by(f64::total_cmp);
    let med_ext = extents.get(extents.len() / 2).copied().unwrap_or(0.0);
    let mut measured = 0usize;
    for v in ion_scans.iter_mut() {
        measured += band(v, med_ext);
    }
    eprintln!(
        "MS1 ion extent scans q25/median/q75 {:?}/{med_ext}/{:?}; sd median {:?}; bands at the measured extent {:.1}",
        extents.get(extents.len() / 4),
        extents.get(3 * extents.len() / 4),
        sds.get(sds.len() / 2),
        measured as f64 / ion_scans.len().max(1) as f64
    );
    per_peak_components.sort_unstable();
    spread.sort_by(f64::total_cmp);
    let q = |v: &[f64], f: f64| v.get(((v.len() as f64 - 1.0) * f) as usize).copied();
    let hist = |k: usize| per_peak_components.iter().filter(|&&c| c == k).count();
    eprintln!(
        "spectra {n}, points/spectrum {:.0}",
        pts_sum as f64 / n.max(1) as f64
    );
    eprintln!(
        "summed peaks/spectrum {:.1}, components/spectrum {:.1}",
        summed_n as f64 / n.max(1) as f64,
        comp_n as f64 / n.max(1) as f64
    );
    eprintln!(
        "summed peaks with 0/1/2/3+ components: {} {} {} {}",
        hist(0),
        hist(1),
        hist(2),
        per_peak_components.iter().filter(|&&c| c >= 3).count()
    );
    eprintln!(
        "intensity share: in components {:.3}, in peaks with >=2 components {:.3}; peaks with >=2 {:.3}",
        comp_int / tot_int.max(1.0),
        multi_int / tot_int.max(1.0),
        peaks_multi as f64 / summed_n.max(1) as f64
    );
    eprintln!(
        "scan spread of components in a multi peak: q25 {:?} median {:?} q75 {:?}",
        q(&spread, 0.25),
        q(&spread, 0.5),
        q(&spread, 0.75)
    );
}
