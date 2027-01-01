//! A file store of PSM queues, so a search can hold its pass-1 pool on disk instead of in memory.
//!
//! Each [`PsmMatch`] is written field by field, floats as their bit patterns, so a read gives back
//! the same values, NaN payloads included. A queue is written in its heap-array order and read back
//! into a heap of the same order, so every later iteration sees the rows the in-memory queue had,
//! in the same order. Site evidence refers to static modification records; the spill keeps a
//! table of the records it has seen (in memory, matched by address) and writes each mark's index
//! into it, so a read gives back the same records.

use std::fs::File;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use model::modification::Modification;
use rayon::prelude::*;

use crate::psm::{CandidateIdxs, PsmFeatures, PsmMatch, TopNQueue};
use crate::sites::{ModMark, SiteEvidence};

/// One chunk of consecutive spectra in the spill file.
struct Chunk {
    first: usize,
    offset: u64,
    /// Byte length of each queue of the chunk, in spectrum order.
    lens: Vec<u32>,
}

/// Writes chunks of PSM queues to one file and reads them back, chunk by chunk.
pub struct QueueSpill {
    path: PathBuf,
    writer: Option<BufWriter<File>>,
    chunks: Vec<Chunk>,
    end: u64,
    spectra: usize,
    /// The modification records of the stored site evidence, in the order first seen.
    mods: Vec<&'static Modification>,
}

impl QueueSpill {
    /// Creates the spill file `path` (removed again when the spill is dropped).
    pub fn create(path: &Path) -> io::Result<Self> {
        let writer = BufWriter::with_capacity(1 << 22, File::create(path)?);
        Ok(Self {
            path: path.to_path_buf(),
            writer: Some(writer),
            chunks: Vec::new(),
            end: 0,
            spectra: 0,
            mods: Vec::new(),
        })
    }

    /// Number of spectra stored, which is the index the next chunk starts at.
    pub fn len(&self) -> usize {
        self.spectra
    }

    pub fn is_empty(&self) -> bool {
        self.spectra == 0
    }

    /// Bytes written so far.
    pub fn bytes(&self) -> u64 {
        self.end
    }

    /// Appends the queues of the next `queues.len()` spectra.
    pub fn push_chunk(&mut self, queues: &[TopNQueue]) -> io::Result<()> {
        for q in queues {
            for m in q.iter_psms() {
                for mark in m.site_evidence.iter().flat_map(|e| &e.marks) {
                    if !self
                        .mods
                        .iter()
                        .any(|&x| std::ptr::eq(x, mark.modification))
                    {
                        self.mods.push(mark.modification);
                    }
                }
            }
        }
        let mods = self.mods.as_slice();
        let bufs: Vec<io::Result<Vec<u8>>> =
            queues.par_iter().map(|q| encode_queue(q, mods)).collect();
        let w = self
            .writer
            .as_mut()
            .ok_or_else(|| io::Error::other("queue spill: write after the last read began"))?;
        let mut lens = Vec::with_capacity(bufs.len());
        let offset = self.end;
        for b in bufs {
            let b = b?;
            let n = u32::try_from(b.len())
                .map_err(|_| io::Error::other("queue spill: one queue above 4 GB"))?;
            w.write_all(&b)?;
            lens.push(n);
            self.end += u64::from(n);
        }
        self.chunks.push(Chunk {
            first: self.spectra,
            offset,
            lens,
        });
        self.spectra += queues.len();
        Ok(())
    }

    /// Calls `f(first, queues)` for every chunk in spectrum order, where `queues` are the chunk's
    /// queues as they were pushed and `first` is the index of its first spectrum. May run more
    /// than once; the first call ends writing.
    pub fn for_each_chunk<E: From<io::Error>>(
        &mut self,
        mut f: impl FnMut(usize, Vec<TopNQueue>) -> Result<(), E>,
    ) -> Result<(), E> {
        if let Some(mut w) = self.writer.take() {
            w.flush()?;
        }
        let mut file = File::open(&self.path)?;
        let mut bytes = Vec::new();
        for c in &self.chunks {
            let total: usize = c.lens.iter().map(|&n| n as usize).sum();
            bytes.resize(total, 0);
            file.seek(SeekFrom::Start(c.offset))?;
            file.read_exact(&mut bytes)?;
            let mut parts = Vec::with_capacity(c.lens.len());
            let mut rest = bytes.as_slice();
            for &n in &c.lens {
                let (a, b) = rest.split_at(n as usize);
                parts.push(a);
                rest = b;
            }
            let mods = self.mods.as_slice();
            let queues = parts
                .into_par_iter()
                .map(|b| decode_queue(b, mods))
                .collect::<io::Result<Vec<_>>>()?;
            f(c.first, queues)?;
        }
        Ok(())
    }
}

impl Drop for QueueSpill {
    fn drop(&mut self) {
        drop(self.writer.take());
        let _ = std::fs::remove_file(&self.path);
    }
}

fn encode_queue(q: &TopNQueue, mods: &[&'static Modification]) -> io::Result<Vec<u8>> {
    let mut w = Vec::with_capacity(8 + q.len() * 360);
    w.extend_from_slice(&q.capacity().to_le_bytes());
    w.extend_from_slice(&(q.len() as u32).to_le_bytes());
    for m in q.iter_psms() {
        encode_psm(&mut w, m, mods)?;
    }
    Ok(w)
}

fn decode_queue(bytes: &[u8], mods: &[&'static Modification]) -> io::Result<TopNQueue> {
    let mut r = Reader(bytes);
    let capacity = r.u32()?;
    let n = r.u32()? as usize;
    let mut psms = Vec::with_capacity(n);
    for _ in 0..n {
        psms.push(decode_psm(&mut r, mods)?);
    }
    if !r.0.is_empty() {
        return Err(io::Error::other("queue spill: bytes left after a queue"));
    }
    Ok(TopNQueue::from_heap_order(capacity, psms))
}

fn put_f32(w: &mut Vec<u8>, x: f32) {
    w.extend_from_slice(&x.to_bits().to_le_bytes());
}

fn put_u32(w: &mut Vec<u8>, x: u32) {
    w.extend_from_slice(&x.to_le_bytes());
}

fn put_tri(w: &mut Vec<u8>, x: Option<bool>) {
    w.push(match x {
        None => 0,
        Some(false) => 1,
        Some(true) => 2,
    });
}

fn encode_site_evidence(
    w: &mut Vec<u8>,
    e: &SiteEvidence,
    mods: &[&'static Modification],
) -> io::Result<()> {
    let SiteEvidence {
        unique_hit,
        unique_miss,
        hit_fraction,
        marks,
    } = e;
    w.extend_from_slice(&unique_hit.to_le_bytes());
    w.extend_from_slice(&unique_miss.to_le_bytes());
    put_f32(w, *hit_fraction);
    put_u32(w, marks.len() as u32);
    for mark in marks {
        let ModMark {
            modification,
            diagnostic,
            loss,
        } = mark;
        let at = mods
            .iter()
            .position(|&x| std::ptr::eq(x, *modification))
            .ok_or_else(|| io::Error::other("queue spill: a modification not in the table"))?;
        put_u32(w, at as u32);
        put_tri(w, *diagnostic);
        put_tri(w, *loss);
    }
    Ok(())
}

fn decode_site_evidence(
    r: &mut Reader<'_>,
    mods: &[&'static Modification],
) -> io::Result<SiteEvidence> {
    let unique_hit = u16::from_le_bytes(r.take()?);
    let unique_miss = u16::from_le_bytes(r.take()?);
    let hit_fraction = r.f32()?;
    let n = r.u32()? as usize;
    let mut marks = Vec::with_capacity(n);
    for _ in 0..n {
        let modification = *mods
            .get(r.u32()? as usize)
            .ok_or_else(|| io::Error::other("queue spill: modification index out of range"))?;
        marks.push(ModMark {
            modification,
            diagnostic: r.tri()?,
            loss: r.tri()?,
        });
    }
    Ok(SiteEvidence {
        unique_hit,
        unique_miss,
        hit_fraction,
        marks,
    })
}

fn encode_psm(w: &mut Vec<u8>, m: &PsmMatch, mods: &[&'static Modification]) -> io::Result<()> {
    let PsmMatch {
        spectrum_idx,
        candidate_idxs,
        charge_used,
        mass_error_ppm,
        score,
        rank_score,
        edge_score,
        activation_method,
        features,
        isotope_offset,
        precursor_mz_override,
        co_isolated,
        site_evidence,
        tie_key,
    } = m;
    w.extend_from_slice(&(*spectrum_idx as u64).to_le_bytes());
    put_u32(w, candidate_idxs.len() as u32);
    for &c in candidate_idxs {
        put_u32(w, c);
    }
    w.push(*charge_used);
    w.extend_from_slice(&mass_error_ppm.to_bits().to_le_bytes());
    put_f32(w, *score);
    put_f32(w, *rank_score);
    w.extend_from_slice(&edge_score.to_le_bytes());
    w.push(activation_code(*activation_method));
    encode_features(w, features);
    w.push(*isotope_offset as u8);
    match precursor_mz_override {
        Some(x) => {
            w.push(1);
            w.extend_from_slice(&x.to_bits().to_le_bytes());
        }
        None => w.push(0),
    }
    w.push(u8::from(*co_isolated));
    match site_evidence {
        Some(e) => {
            w.push(1);
            encode_site_evidence(w, e, mods)?;
        }
        None => w.push(0),
    }
    w.extend_from_slice(&tie_key.to_le_bytes());
    Ok(())
}

fn decode_psm(r: &mut Reader<'_>, mods: &[&'static Modification]) -> io::Result<PsmMatch> {
    let spectrum_idx = r.u64()? as usize;
    let n = r.u32()? as usize;
    let mut candidate_idxs = CandidateIdxs::with_capacity(n);
    for _ in 0..n {
        candidate_idxs.push(r.u32()?);
    }
    Ok(PsmMatch {
        spectrum_idx,
        candidate_idxs,
        charge_used: r.u8()?,
        mass_error_ppm: f64::from_bits(r.u64()?),
        score: r.f32()?,
        rank_score: r.f32()?,
        edge_score: r.u32()? as i32,
        activation_method: activation_of(r.u8()?)?,
        features: decode_features(r)?,
        isotope_offset: r.u8()? as i8,
        precursor_mz_override: match r.u8()? {
            0 => None,
            _ => Some(f64::from_bits(r.u64()?)),
        },
        co_isolated: r.u8()? != 0,
        site_evidence: match r.u8()? {
            0 => None,
            _ => Some(Box::new(decode_site_evidence(r, mods)?)),
        },
        tie_key: r.u64()?,
    })
}

fn activation_code(a: Option<model::activation::ActivationMethod>) -> u8 {
    use model::activation::ActivationMethod as A;
    match a {
        None => 0,
        Some(A::CID) => 1,
        Some(A::ETD) => 2,
        Some(A::HCD) => 3,
        Some(A::PQD) => 4,
        Some(A::UVPD) => 5,
        Some(A::EThcD) => 6,
    }
}

fn activation_of(code: u8) -> io::Result<Option<model::activation::ActivationMethod>> {
    use model::activation::ActivationMethod as A;
    Ok(match code {
        0 => None,
        1 => Some(A::CID),
        2 => Some(A::ETD),
        3 => Some(A::HCD),
        4 => Some(A::PQD),
        5 => Some(A::UVPD),
        6 => Some(A::EThcD),
        _ => return Err(io::Error::other("queue spill: unknown activation code")),
    })
}

fn encode_features(w: &mut Vec<u8>, f: &PsmFeatures) {
    let PsmFeatures {
        num_matched_main_ions,
        longest_b,
        longest_y,
        longest_y_pct,
        matched_ion_ratio,
        explained_ion_current_ratio,
        n_term_ion_current_ratio,
        c_term_ion_current_ratio,
        ms2_ion_current,
        isolation_window_efficiency,
        mean_error_top7,
        stdev_error_top7,
        mean_rel_error_top7,
        stdev_rel_error_top7,
        edge_score,
        precursor_isotope_kl,
        precursor_snr,
        delta_raw_score,
        tailor_score,
        rank_score_float,
        ppm_gaussian_score,
        longest_complementary_ladder,
        complementary_ion_balance,
        neutral_loss_ion_count,
        mean_matched_intensity_rank,
        doubly_charged_matched_ion_count,
        chance_match_surprise,
        unique_match_fraction,
        intensity_signal,
        frag_pred_explained,
        frag_pred_chance_llr,
        frag_topk_observed,
        rich_ion_llr,
        is_refinement,
        num_mods,
        refine_mod_class,
        mod_site_shifted_matched,
        mod_site_shifted_frac,
        mod_site_intens_frac,
        mod_site_localized,
        mod_site_det_count,
        mass_competition_evidence,
        candidate_rank_entropy,
        listwise_score_gap,
        strong_score,
        strong_score_cal,
        delta_rt,
        abs_delta_rt,
        delta_rt_norm,
        ref_competitor,
        ref_best_raw,
        is_variant,
        is_isoform,
        is_chain,
        delta_ref_score,
        isotope_mimic,
        predicted_rt_min,
        isobaric_rt_margin,
        open_site,
        open_loc_score,
        open_loc_margin,
        open_delta,
        open_used_shift,
        novo_log_prob,
        novo_mean_log_prob,
        novo_scored,
    } = f;
    for x in [
        *num_matched_main_ions,
        *longest_b,
        *longest_y,
        *edge_score as u32,
        *longest_complementary_ladder,
        *neutral_loss_ion_count,
        *doubly_charged_matched_ion_count,
        *is_refinement,
        *num_mods,
        *refine_mod_class,
        *ref_competitor,
        *is_variant,
        *is_isoform,
        *is_chain,
        *isotope_mimic,
        u32::from(*open_site),
        u32::from(*open_used_shift),
        u32::from(*novo_scored),
    ] {
        put_u32(w, x);
    }
    for x in [
        *longest_y_pct,
        *matched_ion_ratio,
        *explained_ion_current_ratio,
        *n_term_ion_current_ratio,
        *c_term_ion_current_ratio,
        *ms2_ion_current,
        *isolation_window_efficiency,
        *mean_error_top7,
        *stdev_error_top7,
        *mean_rel_error_top7,
        *stdev_rel_error_top7,
        *precursor_isotope_kl,
        *precursor_snr,
        *delta_raw_score,
        *tailor_score,
        *rank_score_float,
        *ppm_gaussian_score,
        *complementary_ion_balance,
        *mean_matched_intensity_rank,
        *chance_match_surprise,
        *unique_match_fraction,
        *intensity_signal,
        *frag_pred_explained,
        *frag_pred_chance_llr,
        *frag_topk_observed,
        *rich_ion_llr,
        *mod_site_shifted_matched,
        *mod_site_shifted_frac,
        *mod_site_intens_frac,
        *mod_site_localized,
        *mod_site_det_count,
        *mass_competition_evidence,
        *candidate_rank_entropy,
        *listwise_score_gap,
        *strong_score,
        *strong_score_cal,
        *delta_rt,
        *abs_delta_rt,
        *delta_rt_norm,
        *ref_best_raw,
        *delta_ref_score,
        *predicted_rt_min,
        *isobaric_rt_margin,
        *open_loc_score,
        *open_loc_margin,
        *open_delta,
        *novo_log_prob,
        *novo_mean_log_prob,
    ] {
        put_f32(w, x);
    }
}

fn decode_features(r: &mut Reader<'_>) -> io::Result<PsmFeatures> {
    let mut u = [0u32; 18];
    for x in &mut u {
        *x = r.u32()?;
    }
    let mut f = [0f32; 48];
    for x in &mut f {
        *x = r.f32()?;
    }
    let [num_matched_main_ions, longest_b, longest_y, edge_score, longest_complementary_ladder, neutral_loss_ion_count, doubly_charged_matched_ion_count, is_refinement, num_mods, refine_mod_class, ref_competitor, is_variant, is_isoform, is_chain, isotope_mimic, open_site, open_used_shift, novo_scored] =
        u;
    let [longest_y_pct, matched_ion_ratio, explained_ion_current_ratio, n_term_ion_current_ratio, c_term_ion_current_ratio, ms2_ion_current, isolation_window_efficiency, mean_error_top7, stdev_error_top7, mean_rel_error_top7, stdev_rel_error_top7, precursor_isotope_kl, precursor_snr, delta_raw_score, tailor_score, rank_score_float, ppm_gaussian_score, complementary_ion_balance, mean_matched_intensity_rank, chance_match_surprise, unique_match_fraction, intensity_signal, frag_pred_explained, frag_pred_chance_llr, frag_topk_observed, rich_ion_llr, mod_site_shifted_matched, mod_site_shifted_frac, mod_site_intens_frac, mod_site_localized, mod_site_det_count, mass_competition_evidence, candidate_rank_entropy, listwise_score_gap, strong_score, strong_score_cal, delta_rt, abs_delta_rt, delta_rt_norm, ref_best_raw, delta_ref_score, predicted_rt_min, isobaric_rt_margin, open_loc_score, open_loc_margin, open_delta, novo_log_prob, novo_mean_log_prob] =
        f;
    let open_site = u16::try_from(open_site)
        .map_err(|_| io::Error::other("queue spill: open_site out of range"))?;
    Ok(PsmFeatures {
        num_matched_main_ions,
        longest_b,
        longest_y,
        longest_y_pct,
        matched_ion_ratio,
        explained_ion_current_ratio,
        n_term_ion_current_ratio,
        c_term_ion_current_ratio,
        ms2_ion_current,
        isolation_window_efficiency,
        mean_error_top7,
        stdev_error_top7,
        mean_rel_error_top7,
        stdev_rel_error_top7,
        edge_score: edge_score as i32,
        precursor_isotope_kl,
        precursor_snr,
        delta_raw_score,
        tailor_score,
        rank_score_float,
        ppm_gaussian_score,
        longest_complementary_ladder,
        complementary_ion_balance,
        neutral_loss_ion_count,
        mean_matched_intensity_rank,
        doubly_charged_matched_ion_count,
        chance_match_surprise,
        unique_match_fraction,
        intensity_signal,
        frag_pred_explained,
        frag_pred_chance_llr,
        frag_topk_observed,
        rich_ion_llr,
        is_refinement,
        num_mods,
        refine_mod_class,
        mod_site_shifted_matched,
        mod_site_shifted_frac,
        mod_site_intens_frac,
        mod_site_localized,
        mod_site_det_count,
        mass_competition_evidence,
        candidate_rank_entropy,
        listwise_score_gap,
        strong_score,
        strong_score_cal,
        delta_rt,
        abs_delta_rt,
        delta_rt_norm,
        ref_competitor,
        ref_best_raw,
        is_variant,
        is_isoform,
        is_chain,
        delta_ref_score,
        isotope_mimic,
        predicted_rt_min,
        isobaric_rt_margin,
        open_site,
        open_loc_score,
        open_loc_margin,
        open_delta,
        open_used_shift: open_used_shift != 0,
        novo_log_prob,
        novo_mean_log_prob,
        novo_scored: novo_scored != 0,
    })
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> io::Result<[u8; N]> {
        if self.0.len() < N {
            return Err(io::Error::other("queue spill: truncated queue"));
        }
        let (a, b) = self.0.split_at(N);
        self.0 = b;
        Ok(a.try_into().expect("split at N"))
    }

    fn u8(&mut self) -> io::Result<u8> {
        Ok(self.take::<1>()?[0])
    }

    fn u32(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.take()?))
    }

    fn u64(&mut self) -> io::Result<u64> {
        Ok(u64::from_le_bytes(self.take()?))
    }

    fn f32(&mut self) -> io::Result<f32> {
        Ok(f32::from_bits(self.u32()?))
    }

    fn tri(&mut self) -> io::Result<Option<bool>> {
        match self.u8()? {
            0 => Ok(None),
            1 => Ok(Some(false)),
            2 => Ok(Some(true)),
            _ => Err(io::Error::other("queue spill: bad optional flag")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A PSM whose every field differs from the default, including a NaN with a payload.
    fn psm(spectrum_idx: usize, rank_score: f32, salt: u32) -> PsmMatch {
        let s = salt as f32;
        let features = PsmFeatures {
            num_matched_main_ions: 3 + salt,
            longest_y_pct: 0.25 + s,
            edge_score: -7 - salt as i32,
            mean_error_top7: f32::from_bits(0x7fc0_1234),
            strong_score: 11.5 + s,
            open_site: 9,
            open_used_shift: true,
            novo_scored: salt.is_multiple_of(2),
            novo_mean_log_prob: -0.5 - s,
            predicted_rt_min: 42.0 + s,
            ..PsmFeatures::default()
        };
        PsmMatch {
            spectrum_idx,
            candidate_idxs: (0..salt % 6).map(|i| 100 + i).collect(),
            charge_used: 2 + (salt % 3) as u8,
            mass_error_ppm: -1.25 + f64::from(salt),
            score: 20.0 + s,
            rank_score,
            edge_score: 5,
            activation_method: salt
                .is_multiple_of(2)
                .then_some(model::activation::ActivationMethod::HCD),
            features,
            isotope_offset: -1,
            precursor_mz_override: salt.is_multiple_of(3).then_some(612.345_678_9),
            co_isolated: salt % 2 == 1,
            site_evidence: None,
            tie_key: 0xdead_beef_0000 + u64::from(salt),
        }
    }

    fn queue(spectrum_idx: usize, n: u32) -> TopNQueue {
        let mut q = TopNQueue::new(n.max(1) + 2);
        for i in 0..n {
            q.push(psm(spectrum_idx, (i * 7 % 5) as f32, i));
        }
        q.shrink_to_fit();
        q
    }

    fn same(a: &TopNQueue, b: &TopNQueue) {
        assert_eq!(a.capacity(), b.capacity());
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter_psms().zip(b.iter_psms()) {
            assert_eq!(format!("{x:?}"), format!("{y:?}"));
            assert_eq!(
                x.features.mean_error_top7.to_bits(),
                y.features.mean_error_top7.to_bits()
            );
        }
    }

    #[test]
    fn chunks_read_back_as_the_queues_pushed_in_heap_order() {
        let dir = tempfile::tempdir().unwrap();
        let mut spill = QueueSpill::create(&dir.path().join("q.spill")).unwrap();
        let first: Vec<TopNQueue> = (0..5).map(|i| queue(i, i as u32 * 3)).collect();
        let second: Vec<TopNQueue> = (5..8).map(|i| queue(i, 7)).collect();
        spill.push_chunk(&first).unwrap();
        spill.push_chunk(&second).unwrap();
        assert_eq!(spill.len(), 8);
        for _ in 0..2 {
            let mut seen = Vec::new();
            spill
                .for_each_chunk(|start, qs| -> io::Result<()> {
                    seen.push((start, qs));
                    Ok(())
                })
                .unwrap();
            assert_eq!(seen.len(), 2);
            assert_eq!((seen[0].0, seen[1].0), (0, 5));
            for (a, b) in first
                .iter()
                .chain(&second)
                .zip(seen.iter().flat_map(|s| &s.1))
            {
                same(a, b);
            }
        }
    }

    #[test]
    fn a_read_queue_keeps_its_capacity_and_rank_order() {
        let dir = tempfile::tempdir().unwrap();
        let mut spill = QueueSpill::create(&dir.path().join("q.spill")).unwrap();
        let q = queue(0, 9);
        spill.push_chunk(std::slice::from_ref(&q)).unwrap();
        let mut back = None;
        spill
            .for_each_chunk(|_, mut qs| -> io::Result<()> {
                back = qs.pop();
                Ok(())
            })
            .unwrap();
        let mut back = back.unwrap();
        back.push(psm(0, 100.0, 50));
        let mut orig = q;
        orig.push(psm(0, 100.0, 50));
        let a: Vec<String> = orig
            .into_rank_sorted_vec()
            .iter()
            .map(|m| format!("{m:?}"))
            .collect();
        let b: Vec<String> = back
            .into_rank_sorted_vec()
            .iter()
            .map(|m| format!("{m:?}"))
            .collect();
        assert_eq!(a, b);
    }

    #[test]
    fn site_evidence_reads_back_with_the_same_modification_records() {
        use model::modification::{leak_mod, ModLocation, Modification, ResidueSpec};
        let ox = leak_mod(Modification::new(
            "Oxidation",
            15.994915,
            ResidueSpec::Specific(b'M'),
            ModLocation::Anywhere,
            false,
        ));
        let ph = leak_mod(Modification::new(
            "Phospho",
            79.966331,
            ResidueSpec::Specific(b'S'),
            ModLocation::Anywhere,
            false,
        ));
        let evidence = |marks: Vec<ModMark>| {
            Some(Box::new(SiteEvidence {
                unique_hit: 7,
                unique_miss: 3,
                hit_fraction: 0.375,
                marks,
            }))
        };
        let mark = |modification, diagnostic, loss| ModMark {
            modification,
            diagnostic,
            loss,
        };
        let dir = tempfile::tempdir().unwrap();
        let mut spill = QueueSpill::create(&dir.path().join("q.spill")).unwrap();
        let mut a = TopNQueue::new(3);
        let mut m = psm(0, 1.0, 1);
        m.site_evidence = evidence(vec![mark(ox, None, Some(true))]);
        a.push(m);
        let mut b = TopNQueue::new(3);
        let mut m = psm(1, 2.0, 2);
        m.site_evidence = evidence(vec![
            mark(ph, Some(false), None),
            mark(ox, Some(true), Some(false)),
        ]);
        b.push(m);
        b.push(psm(1, 3.0, 3));
        spill.push_chunk(std::slice::from_ref(&a)).unwrap();
        spill.push_chunk(std::slice::from_ref(&b)).unwrap();
        let mut back = Vec::new();
        spill
            .for_each_chunk(|_, qs| -> io::Result<()> {
                back.extend(qs);
                Ok(())
            })
            .unwrap();
        for (x, y) in [&a, &b].into_iter().zip(&back) {
            same(x, y);
            for (p, q) in x.iter_psms().zip(y.iter_psms()) {
                let (pm, qm): (Vec<_>, Vec<_>) = (
                    p.site_evidence.iter().flat_map(|e| &e.marks).collect(),
                    q.site_evidence.iter().flat_map(|e| &e.marks).collect(),
                );
                assert_eq!(pm.len(), qm.len());
                for (u, v) in pm.iter().zip(&qm) {
                    assert!(std::ptr::eq(u.modification, v.modification));
                }
            }
        }
    }

    #[test]
    fn the_file_goes_with_the_spill() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("q.spill");
        let mut spill = QueueSpill::create(&path).unwrap();
        spill.push_chunk(&[queue(0, 2)]).unwrap();
        assert!(path.exists());
        drop(spill);
        assert!(!path.exists());
    }
}
