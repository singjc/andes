use super::*;

fn gauss_ions(len: usize, apex: f64, sd: f64, scale: &[f32]) -> Vec<[f32; TOP_IONS]> {
    (0..len)
        .map(|k| {
            let g = (-0.5 * ((k as f64 - apex) / sd).powi(2)).exp() as f32;
            let mut row = [0f32; TOP_IONS];
            for (j, s) in scale.iter().enumerate() {
                row[j] = s * g;
            }
            row
        })
        .collect()
}

fn add(a: &mut [[f32; TOP_IONS]], b: &[[f32; TOP_IONS]]) {
    for (x, y) in a.iter_mut().zip(b) {
        for j in 0..TOP_IONS {
            x[j] += y[j];
        }
    }
}

#[test]
fn the_co_eluting_peak_ranks_before_a_single_ion_spike() {
    let scale = [100.0, 80.0, 60.0, 40.0];
    let mut x = gauss_ions(CYCLES, 50.0, 2.0, &scale);
    let mut spike = gauss_ions(CYCLES, 15.0, 1.5, &[0.0, 0.0, 0.0, 0.0]);
    spike[15][0] = 1000.0;
    spike[14][0] = 400.0;
    spike[16][0] = 400.0;
    add(&mut x, &spike);
    let valid = vec![true; CYCLES];
    let p = peaks(&x, &valid, 4);
    assert_eq!(p.len(), 2, "{p:?}");
    assert_eq!(p[0].apex, 50, "the co-eluting peak first: {p:?}");
    assert_eq!(p[1].apex, 15);
    assert!(p[0].coel > 3.5 && p[1].coel < 0.5, "{p:?}");
    assert!(p[0].lo < 50 && p[0].hi > 50);
}

#[test]
fn maxima_across_a_shallow_valley_merge_into_the_higher_one() {
    let scale = [100.0, 80.0, 60.0];
    let mut x = gauss_ions(CYCLES, 30.0, 2.0, &scale);
    add(&mut x, &gauss_ions(CYCLES, 34.0, 2.0, &[90.0, 72.0, 54.0]));
    let valid = vec![true; CYCLES];
    let p = peaks(&x, &valid, 3);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].apex >= 30 && p[0].apex <= 32, "{p:?}");
    let mut y = gauss_ions(CYCLES, 20.0, 1.5, &scale);
    add(&mut y, &gauss_ions(CYCLES, 40.0, 1.5, &[90.0, 72.0, 54.0]));
    assert_eq!(peaks(&y, &valid, 3).len(), 2, "a deep valley keeps both");
}

#[test]
fn no_signal_gives_no_peak_and_invalid_cycles_count_as_zero() {
    let x = vec![[0f32; TOP_IONS]; CYCLES];
    assert!(peaks(&x, &[true; CYCLES], 6).is_empty());
    let y = gauss_ions(CYCLES, 10.0, 2.0, &[50.0, 50.0]);
    let mut valid = vec![true; CYCLES];
    for v in valid.iter_mut().take(20) {
        *v = false;
    }
    assert!(peaks(&y, &valid, 2).iter().all(|p| p.apex >= 19), "{:?}", peaks(&y, &valid, 2));
}

#[test]
fn robust_z_scales_by_the_floor_over_an_empty_background() {
    let mut s = vec![0.0; 30];
    s[15] = 10.0;
    assert!((robust_z(&s, 15, 14, 17, 2.0) - 5.0).abs() < 1e-12);
    assert_eq!(robust_z(&[1.0, 2.0], 0, 0, 2, 1.0), 0.0, "no background");
    let noisy: Vec<f64> = (0..30).map(|k| if k == 15 { 50.0 } else { (k % 3) as f64 }).collect();
    let z = robust_z(&noisy, 15, 14, 17, 0.0);
    assert!(z > 10.0, "{z}");
}

#[test]
fn a_clean_library_like_peak_scores_high_on_every_matched_filter_column() {
    let pred = [100.0f32, 64.0, 36.0, 16.0];
    let scale: Vec<f32> = pred.to_vec();
    let x = gauss_ions(CYCLES, 36.0, 2.0, &scale);
    let valid = vec![true; CYCLES];
    let f = mt_features(&x, &valid, 4, &pred, 36, (32, 41), 3.9, 1.0);
    assert!(f[2] == 4.0 && f[3] == 4.0, "every ion above z 3: {f:?}");
    assert!(f[4] > 0.99 && f[5] == 4.0, "leave-one-out correlation: {f:?}");
    assert!(f[6] > 0.97 && f[6] < 0.98, "cosine of library-shaped intensities to sqrt library: {f:?}");
    assert!(f[7].abs() < 1e-6, "the top ion holds its library share: {f:?}");
    assert!((f[9] - 3.9 / 4.0).abs() < 1e-12);
    let off = mt_features(&x, &valid, 4, &pred, 10, (9, 12), 0.0, 1.0);
    assert!(off[0] < f[0] && off[8] < f[8], "{off:?} vs {f:?}");
    assert_eq!(mt_features(&x, &valid, 1, &pred, 36, (32, 41), 1.0, 1.0), [0.0; MT_COLUMNS.len()]);
}

#[test]
fn a_target_and_its_permuted_decoy_share_a_fold() {
    assert_eq!(fold_of("PEPTIDEK"), fold_of("EDITPEPK"));
    assert_eq!(fold_of("PEPTIDEK"), fold_of("KEDITPEP"));
    let folds: Vec<usize> = ["AAK", "CCK", "DDK", "EEK", "FFK", "GGK", "HHK", "IIK"]
        .iter()
        .map(|s| fold_of(s))
        .collect();
    assert!(folds.contains(&0) && folds.contains(&1), "{folds:?}");
}

#[test]
fn the_discriminant_points_at_the_informative_column() {
    let mut m = Moments::new(2);
    for i in 0..200 {
        let noise = ((i * 7919) % 101) as f64 / 101.0 - 0.5;
        m.push(true, &[2.0 + noise, noise * 3.0]);
        m.push(false, &[noise, -noise * 3.0]);
    }
    let w = m.fit(50.0).unwrap();
    assert!(w[0] > 0.0 && w[0].abs() > 5.0 * w[1].abs(), "{w:?}");
    assert!(m.fit(500.0).is_none(), "too few rows");
    let mut flat = Moments::new(1);
    for _ in 0..100 {
        flat.push(true, &[1.0]);
        flat.push(false, &[1.0]);
    }
    assert!(flat.fit(50.0).is_none(), "no variance");
}

#[test]
fn the_noise_median_is_the_middle_intensity() {
    let mut h = NoiseHist::default();
    assert!(h.median().is_none());
    for v in [10.0f32, 100.0, 1000.0, 0.0, -1.0] {
        h.push(v);
    }
    assert_eq!(h.count(), 3);
    let m = h.median().unwrap();
    assert!((m / 100.0 - 1.0).abs() < 0.02, "{m}");
}
