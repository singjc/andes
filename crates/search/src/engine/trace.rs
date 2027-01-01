//! Diagnostic, not product behaviour: trace named precursors through the DIA pass-1 candidate
//! selection. Off unless `ANDES_DIA_TRACE` names a file of `sequence<TAB>charge<TAB>neutral
//! mass<TAB>RT start s<TAB>RT stop s` lines (for example DIA-NN precursors andes never nominated,
//! with DIA-NN's own elution bounds). For every DIA spectrum inside a traced precursor's elution
//! bounds whose isolation window holds its
//! mass at its charge, one line goes to stderr: spectrum title, RT, mobility window, sequence,
//! charge, whether the MS1 gate accepts its mass, and whether the fragment-index selection kept it.
//! The vote cut also reports the precursor's fragment votes (`lt_floor` when it had fewer than
//! the match floor), its rank key, the key of the worst form the cut kept, and how many it kept.

use std::cell::RefCell;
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

/// One vote-cut entry stashed for the trace: form id, votes, rank key.
pub(crate) type VoteEntry = (u32, u16, f64);

/// The vote entries near a traced mass, the key of the worst kept form and the number kept,
/// from the last vote cut of this thread.
type Stash = (Vec<VoteEntry>, f64, usize);

thread_local! {
    static STASH: RefCell<Stash> = const { RefCell::new((Vec::new(), f64::NAN, 0)) };
}

pub(crate) fn active() -> bool {
    !traced().is_empty()
}

/// Whether a traced precursor's neutral mass lies within 0.02 Da of `mass`.
pub(crate) fn near_traced(mass: f64) -> bool {
    let t = traced();
    let a = t.partition_point(|x| x.mass < mass - 0.02);
    t.get(a).is_some_and(|x| x.mass <= mass + 0.02)
}

pub(crate) fn stash(entries: Vec<VoteEntry>, cut: f64, kept: usize) {
    STASH.with(|s| *s.borrow_mut() = (entries, cut, kept));
}

pub(crate) fn take_stash() -> Stash {
    STASH.with(|s| std::mem::replace(&mut *s.borrow_mut(), (Vec::new(), f64::NAN, 0)))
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
    voted: &[(Candidate, u16, f64)],
    cut: f64,
    kept_n: usize,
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
            let vote = voted
                .iter()
                .find(|(c, _, _)| (c.peptide.mass() - x.mass).abs() < 0.01 && stripped(c) == x.seq);
            let (votes, key) = vote.map_or(("lt_floor".to_string(), f64::NAN), |(_, v, k)| {
                (v.to_string(), *k)
            });
            eprintln!(
                "dia_trace\t{}\t{rt:.1}\t{:?}\t{}\t{z}\tgate={}\tselected={kept}\tcands={}\t\
                 votes={votes}\tkey={key:.2}\tcut={cut:.2}\tkept_n={kept_n}",
                spec.title,
                spec.mobility_window,
                x.seq,
                gate(x.mass),
                cands.len()
            );
        }
    }
}
