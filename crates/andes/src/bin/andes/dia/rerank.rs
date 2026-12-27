//! The per-scan and per-peptidoform cut of the DIA PIN, between the MS2 re-rank and the
//! co-elution columns.

use std::path::Path;
use std::time::Instant;

use model::stats::MAD_TO_SD;
use rayon::prelude::*;

use super::{
    spectrum_key, RERANK_FEATURE, RERANK_RT_DIFF, RERANK_RT_MISSING, RERANK_RT_TRIM_ROUNDS,
    RERANK_RT_TRIM_SIGMAS,
};

fn median_mut(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// Keeps the best `keep` rows of every scan of the PIN (by RawScore, the MS2 spectral angle and
/// the RT term) and, when `keep_per_peptide` is above zero, also the best that many rows of every
/// peptidoform anywhere in the run; returns the SpecIds of the dropped rows when `want_dropped`,
/// an empty set otherwise, which saves holding every dropped id when no output needs them.
///
/// The per-scan cut alone prefers a peptide's emptiest spectra: a candidate is kept where it has
/// few competitors, which on diaPASEF is often a scan off the elution peak where it matches one
/// fragment, and dropped at the crowded scan where it matches ten. Keeping each peptidoform's best
/// row as well gives the rescoring one row per peptide that is not chosen by how crowded its
/// spectrum was.
pub(crate) fn rerank_pin(
    pin: &Path,
    keep: usize,
    keep_per_peptide: usize,
    want_dropped: bool,
) -> Result<std::collections::HashSet<String>, String> {
    use std::io::{BufRead, BufReader};
    let t0 = Instant::now();
    let err = |e: std::io::Error| format!("{}: {e}", pin.display());
    let header = {
        let mut lines = BufReader::new(std::fs::File::open(pin).map_err(err)?).lines();
        lines.next().transpose().map_err(err)?.unwrap_or_default()
    };
    let h: Vec<&str> = header.split('\t').collect();
    let at = |n: &str| h.iter().position(|c| *c == n);
    let (Some(c_scan), Some(c_raw), Some(c_ms2)) =
        (at("ScanNr"), at("RawScore"), at(RERANK_FEATURE))
    else {
        return Ok(Default::default());
    };
    let c_rt = at(RERANK_RT_DIFF).zip(at(RERANK_RT_MISSING));
    let c_label = at("Label");
    let c_run = at("FileName");
    // The peptidoform key of a row: its residues with modifications, and the charge one-hot
    // columns, so the same sequence at two charges stays two precursors.
    let c_pep = (keep_per_peptide > 0).then(|| at("Peptide")).flatten();
    let c_charges: Vec<usize> = c_pep
        .map(|_| {
            ["charge2", "charge3", "charge4"]
                .iter()
                .filter_map(|n| at(n))
                .collect()
        })
        .unwrap_or_default();
    let need = c_scan
        .max(c_raw)
        .max(c_ms2)
        .max(c_rt.map_or(0, |(a, b)| a.max(b)))
        .max(c_label.unwrap_or(0))
        .max(c_run.unwrap_or(0))
        .max(c_pep.unwrap_or(0))
        .max(c_charges.iter().copied().max().unwrap_or(0))
        + 1;
    let mut group_of: rustc_hash::FxHashMap<String, u32> = rustc_hash::FxHashMap::default();
    let mut pep_of: rustc_hash::FxHashMap<String, u32> = rustc_hash::FxHashMap::default();
    let mut key = String::new();
    let mut pep_key = String::new();
    let mut run_of: rustc_hash::FxHashMap<String, u32> = rustc_hash::FxHashMap::default();
    let mut group = Vec::new();
    let mut pep: Vec<u32> = Vec::new();
    let mut raw = Vec::new();
    let mut ms2 = Vec::new();
    let mut rt_diff = Vec::new();
    let mut target = Vec::new();
    let mut run = Vec::new();
    struct Row<'a> {
        spectrum: &'a str,
        scan: &'a str,
        peptide: Option<(&'a str, [&'a str; 3])>,
        raw: f64,
        ms2: f64,
        rt_diff: f64,
        target: bool,
        run: &'a str,
    }
    crate::dia::blocks::read_blocks(
        pin,
        |_| Ok(()),
        |_, lines| {
            let parsed: Vec<Option<Row<'_>>> = lines
                .par_iter()
                .map(|l| {
                    let x: Vec<&str> = l.splitn(need + 1, '\t').collect();
                    if x.len() < need {
                        return None;
                    }
                    let (r, m) = (x[c_raw].parse::<f64>(), x[c_ms2].parse::<f64>());
                    let (rt_diff, target, run) = match c_rt {
                        Some((cd, cm)) => {
                            let missing = x[cm].parse::<f64>() != Ok(0.0);
                            (
                                if missing {
                                    f64::NAN
                                } else {
                                    x[cd].parse::<f64>().unwrap_or(f64::NAN)
                                },
                                c_label.is_some_and(|c| x[c] == "1"),
                                c_run.map_or("", |c| x[c]),
                            )
                        }
                        None => (f64::NAN, false, ""),
                    };
                    Some(Row {
                        spectrum: spectrum_key(x[0], x[c_scan]),
                        scan: x[c_scan],
                        peptide: c_pep.map(|c| {
                            let mut z = ["", "", ""];
                            for (k, &ci) in c_charges.iter().enumerate().take(3) {
                                z[k] = x[ci];
                            }
                            (x[c], z)
                        }),
                        raw: r.unwrap_or(f64::NAN),
                        ms2: m.unwrap_or(f64::NAN),
                        rt_diff,
                        target,
                        run,
                    })
                })
                .collect();
            for r in parsed {
                let Some(r) = r else {
                    return Err(format!("{}: short row while re-ranking", pin.display()));
                };
                key.clear();
                key.push_str(r.spectrum);
                key.push('\t');
                key.push_str(r.scan);
                let g = match group_of.get(&key) {
                    Some(&g) => g,
                    None => {
                        let g = group_of.len() as u32;
                        group_of.insert(key.clone(), g);
                        g
                    }
                };
                group.push(g);
                if let Some((peptide, charges)) = r.peptide {
                    pep_key.clear();
                    pep_key.push_str(peptide);
                    for z in charges {
                        pep_key.push('\t');
                        pep_key.push_str(z);
                    }
                    let p = match pep_of.get(&pep_key) {
                        Some(&p) => p,
                        None => {
                            let p = pep_of.len() as u32;
                            pep_of.insert(pep_key.clone(), p);
                            p
                        }
                    };
                    pep.push(p);
                }
                raw.push(r.raw);
                ms2.push(r.ms2);
                if c_rt.is_some() {
                    rt_diff.push(r.rt_diff);
                    target.push(r.target);
                    let id = match run_of.get(r.run) {
                        Some(&id) => id,
                        None => {
                            let id = run_of.len() as u32;
                            run_of.insert(r.run.to_string(), id);
                            id
                        }
                    };
                    run.push(id);
                }
            }
            Ok(())
        },
    )?;
    drop(group_of);
    let n_rows = group.len();
    let z = |v: &[f64]| -> Vec<f64> {
        let f: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
        let n = f.len().max(1) as f64;
        let mean = f.iter().sum::<f64>() / n;
        let sd = (f.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n).sqrt();
        v.iter()
            .map(|x| {
                if x.is_finite() && sd > 0.0 {
                    (x - mean) / sd
                } else {
                    0.0
                }
            })
            .collect()
    };
    let (zr, zm) = (z(&raw), z(&ms2));
    drop((raw, ms2));
    let mut score: Vec<f64> = zr.iter().zip(&zm).map(|(a, b)| a + b).collect();
    drop((zr, zm));
    if !rt_diff.is_empty() {
        let mut names: Vec<(String, u32)> = run_of.into_iter().collect();
        names.sort_unstable();
        add_rt_term(&mut score, &rt_diff, &target, &run, &group, &names);
    }
    drop((rt_diff, target, run));
    let (keep_row, per_peptide) = mark_kept(&group, &pep, &score, keep, keep_per_peptide);
    drop((pep, score, group));
    let kept = keep_row.iter().filter(|k| **k).count();
    let dropped = write_kept_rows(pin, &header, &keep_row, want_dropped)?;
    log::info!(
        "kept {kept} of {n_rows} PIN rows, {keep} per scan by RawScore + {RERANK_FEATURE}{} [{:.2}s]",
        if keep_per_peptide > 0 {
            format!(", plus {per_peptide} as the best {keep_per_peptide} of a peptidoform")
        } else {
            String::new()
        },
        t0.elapsed().as_secs_f64()
    );
    Ok(dropped)
}

/// Rewrites `pin` with the rows `keep_row` marks, through a temporary file that replaces it only
/// on success, and returns the SpecIds of the dropped rows when `want_dropped`.
fn write_kept_rows(
    pin: &Path,
    header: &str,
    keep_row: &[bool],
    want_dropped: bool,
) -> Result<std::collections::HashSet<String>, String> {
    use std::io::{BufWriter, Write};
    let n_rows = keep_row.len();
    let kept = keep_row.iter().filter(|k| **k).count();
    let mut dropped =
        std::collections::HashSet::with_capacity(if want_dropped { n_rows - kept } else { 0 });
    let tmp = pin.with_file_name(format!(
        "{}.rerank.tmp",
        pin.file_name()
            .map_or_else(|| "pin".into(), |n| n.to_string_lossy())
    ));
    let io = |e: std::io::Error| format!("{}: {e}", tmp.display());
    let mut write_kept = || -> Result<(), String> {
        let mut w = BufWriter::new(std::fs::File::create(&tmp).map_err(io)?);
        w.write_all(header.as_bytes()).map_err(io)?;
        w.write_all(b"\n").map_err(io)?;
        let mut rows = 0usize;
        crate::dia::blocks::read_blocks(
            pin,
            |_| Ok(()),
            |first, lines| {
                if first + lines.len() > n_rows {
                    return Err(format!("{}: changed while re-ranking", pin.display()));
                }
                let parts: Vec<(String, Vec<String>)> = lines
                    .par_chunks(crate::dia::blocks::LINES_PER_TASK)
                    .enumerate()
                    .map(|(c, chunk)| {
                        let mut buf = String::new();
                        let mut gone = Vec::new();
                        for (j, l) in chunk.iter().enumerate() {
                            if keep_row[first + c * crate::dia::blocks::LINES_PER_TASK + j] {
                                buf.push_str(l);
                                buf.push('\n');
                            } else if want_dropped {
                                gone.push(l.split('\t').next().unwrap_or_default().to_string());
                            }
                        }
                        (buf, gone)
                    })
                    .collect();
                for (buf, gone) in parts {
                    w.write_all(buf.as_bytes()).map_err(io)?;
                    dropped.extend(gone);
                }
                rows = first + lines.len();
                Ok(())
            },
        )?;
        if rows != n_rows {
            return Err(format!("{}: changed while re-ranking", pin.display()));
        }
        w.flush().map_err(io)?;
        drop(w);
        std::fs::rename(&tmp, pin)
            .map_err(|e| format!("{} -> {}: {e}", tmp.display(), pin.display()))
    };
    if let Err(e) = write_kept() {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    Ok(dropped)
}

/// Marks the rows to keep: the best `keep` of every scan `group`, and when `keep_per_peptide` is
/// above zero the best that many of every peptidoform in `pep` as well. Returns the mask and how
/// many rows only the peptidoform rule kept.
///
/// The per-scan rule alone prefers a peptide's emptiest spectra, where it has few competitors,
/// over the crowded scan at its elution apex where it matches most of its fragments. Ranking the
/// same rows a second time by peptidoform gives each one its best row whatever the crowding was.
fn mark_kept(
    group: &[u32],
    pep: &[u32],
    score: &[f64],
    keep: usize,
    keep_per_peptide: usize,
) -> (Vec<bool>, usize) {
    let n_rows = group.len();
    // The rows of one key, best score first; ties keep the earlier row of the PIN.
    let ranked = |by: &[u32]| {
        let mut order: Vec<usize> = (0..n_rows).collect();
        order.par_sort_unstable_by(|&a, &b| {
            by[a]
                .cmp(&by[b])
                .then(score[b].total_cmp(&score[a]))
                .then(a.cmp(&b))
        });
        order
    };
    let mut keep_row = vec![false; n_rows];
    let mark = |by: &[u32], top: usize, mask: &mut Vec<bool>| {
        let order = ranked(by);
        let mut added = 0usize;
        let mut i = 0;
        while i < order.len() {
            let mut j = i;
            while j < order.len() && by[order[j]] == by[order[i]] {
                if j - i < top && !mask[order[j]] {
                    mask[order[j]] = true;
                    added += 1;
                }
                j += 1;
            }
            i = j;
        }
        added
    };
    mark(group, keep, &mut keep_row);
    let per_peptide = if keep_per_peptide > 0 && pep.len() == n_rows {
        mark(pep, keep_per_peptide, &mut keep_row)
    } else {
        0
    };
    (keep_row, per_peptide)
}

/// Adds the RT term of [`search::dia`] to the re-rank score of every row, with the
/// spread fitted per run (`run`, the id of the PIN's FileName in `names`, sorted by name; one
/// run without it): the target winners (best row of a scan `group` by the re-rank score) in the
/// better half of their run by that score give `MAD_TO_SD * median |RT difference|`,
/// re-estimated on the winners within `RERANK_RT_TRIM_SIGMAS` sigmas for
/// `RERANK_RT_TRIM_ROUNDS` rounds. A run with fewer than
/// [`search::dia::MIN_ANCHORS`] winners keeps the score without the term.
fn add_rt_term(
    score: &mut [f64],
    rt_diff: &[f64],
    target: &[bool],
    run: &[u32],
    group: &[u32],
    names: &[(String, u32)],
) {
    let n_groups = group.iter().max().map_or(0, |g| *g as usize + 1);
    let mut best = vec![usize::MAX; n_groups];
    for (i, &g) in group.iter().enumerate() {
        let b = &mut best[g as usize];
        if *b == usize::MAX || score[i].total_cmp(&score[*b]).is_gt() {
            *b = i;
        }
    }
    let mut winners: Vec<Vec<usize>> = vec![Vec::new(); names.len()];
    for &i in &best {
        if i != usize::MAX && target[i] && rt_diff[i].is_finite() {
            winners[run[i] as usize].push(i);
        }
    }
    drop(best);
    let mut sigma = vec![f64::NAN; names.len()];
    for (f, id) in names {
        let w = &mut winners[*id as usize];
        if w.is_empty() {
            continue;
        }
        w.sort_by(|&a, &b| score[b].total_cmp(&score[a]).then(a.cmp(&b)));
        w.truncate(w.len().div_ceil(2));
        let d: Vec<f64> = w.iter().map(|&i| rt_diff[i].abs()).collect();
        let mut s = f64::INFINITY;
        for _ in 0..RERANK_RT_TRIM_ROUNDS {
            let mut kept: Vec<f64> = d
                .iter()
                .copied()
                .filter(|v| *v < RERANK_RT_TRIM_SIGMAS * s)
                .collect();
            if kept.len() < search::dia::MIN_ANCHORS {
                break;
            }
            s = MAD_TO_SD * median_mut(&mut kept);
        }
        if s.is_finite() && s > 0.0 {
            log::info!(
                target: "dia",
                "re-rank RT term: run {f:?}: sigma {s:.3} min from {} target winners",
                w.len()
            );
            sigma[*id as usize] = s;
        }
    }
    for i in 0..score.len() {
        let s = sigma[run[i] as usize];
        if s.is_finite() {
            score[i] += search::dia::rt_penalty(rt_diff[i], s);
        }
    }
}
