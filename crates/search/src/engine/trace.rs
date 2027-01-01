//! Diagnostic, not product behaviour: trace named precursors through the DIA pass-1 candidate
//! selection. Off unless `ANDES_DIA_TRACE` names a file of `sequence<TAB>charge<TAB>neutral
//! mass<TAB>RT start s<TAB>RT stop s` lines (for example DIA-NN precursors andes never nominated,
//! with DIA-NN's own elution bounds). For every DIA spectrum inside a traced precursor's elution
//! bounds whose isolation window holds its
//! mass at its charge, one line goes to stderr: spectrum title, RT, mobility window, sequence,
//! charge, whether the MS1 gate accepts its mass, and whether the fragment-index selection kept it.

use std::sync::OnceLock;

use model::spectrum::Spectrum;

use crate::candidates::Candidate;

struct Traced {
    seq: String,
    charge: u8,
    mass: f64,
    rt: (f64, f64),
}

fn traced() -> &'static [Traced] {
    static T: OnceLock<Vec<Traced>> = OnceLock::new();
    T.get_or_init(|| {
        let Ok(path) = std::env::var("ANDES_DIA_TRACE") else {
            return Vec::new();
        };
        let Ok(text) = std::fs::read_to_string(path) else {
            return Vec::new();
        };
        let mut v: Vec<Traced> = text
            .lines()
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                Some(Traced {
                    seq: f.first()?.to_string(),
                    charge: f.get(1)?.parse().ok()?,
                    mass: f.get(2)?.parse().ok()?,
                    rt: (f.get(3)?.parse().ok()?, f.get(4)?.parse().ok()?),
                })
            })
            .collect();
        v.sort_by(|a, b| a.mass.total_cmp(&b.mass));
        v
    })
}

fn stripped(c: &Candidate) -> String {
    c.peptide
        .residues
        .iter()
        .map(|aa| aa.residue as char)
        .collect()
}

pub(super) fn trace_spectrum(
    spec: &Spectrum,
    windows: &[(u8, f64, f64)],
    gate: &dyn Fn(f64) -> bool,
    cands: &[Candidate],
) {
    let t = traced();
    if t.is_empty() {
        return;
    }
    let Some(rt) = spec.rt_seconds else {
        return;
    };
    for &(z, lo, hi) in windows {
        let a = t.partition_point(|x| x.mass < lo);
        for x in t[a..].iter().take_while(|x| x.mass <= hi) {
            if x.charge != z || rt < x.rt.0 || rt > x.rt.1 {
                continue;
            }
            let kept = cands
                .iter()
                .any(|c| (c.peptide.mass() - x.mass).abs() < 0.01 && stripped(c) == x.seq);
            eprintln!(
                "dia_trace\t{}\t{rt:.1}\t{:?}\t{}\t{z}\tgate={}\tselected={kept}\tcands={}",
                spec.title,
                spec.mobility_window,
                x.seq,
                gate(x.mass),
                cands.len()
            );
        }
    }
}
