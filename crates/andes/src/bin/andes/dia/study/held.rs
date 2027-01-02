//! The finished runs' rescoring results of a DIA study, held in a scratch file until protein
//! inference reads them, so the study holds one run's maps in memory instead of every run's.
//!
//! Each entry is written field by field, floats as their bit patterns, so a read gives back the
//! same values. Entries are read back in the order they were written, so the maps get the same
//! entries (a later key replaces an earlier one, as in `HashMap::extend`).

use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

use output::PercolatorPsm;

use super::PsmMap;

/// The scratch file of the held maps; the file is removed when this is dropped.
pub(super) struct HeldPsms {
    w: BufWriter<File>,
    path: tempfile::TempPath,
    entries: [usize; 2],
}

impl HeldPsms {
    pub(super) fn create(dir: &Path) -> Result<Self, String> {
        let f = tempfile::Builder::new()
            .prefix("andes-study-psms")
            .tempfile_in(dir)
            .map_err(|e| format!("create a scratch file in {}: {e}", dir.display()))?;
        let (file, path) = f.into_parts();
        Ok(Self {
            w: BufWriter::new(file),
            path,
            entries: [0, 0],
        })
    }

    /// Writes run `run`'s target and decoy maps, each key as `run<TAB>id`.
    pub(super) fn push(
        &mut self,
        run: &str,
        targets: PsmMap,
        decoys: PsmMap,
    ) -> Result<(), String> {
        let err = |e: std::io::Error| format!("write {}: {e}", self.path.display());
        for (decoy, map) in [(0u8, targets), (1u8, decoys)] {
            for (id, p) in map {
                let mut b = Vec::with_capacity(160);
                b.push(decoy);
                put_str(&mut b, &format!("{run}\t{id}"));
                encode(&mut b, &p);
                self.w.write_all(&b).map_err(err)?;
                self.entries[decoy as usize] += 1;
            }
        }
        Ok(())
    }

    /// The held target and decoy maps.
    pub(super) fn into_maps(mut self) -> Result<(PsmMap, PsmMap), String> {
        let path = self.path.to_path_buf();
        let err = |e: std::io::Error| format!("{}: {e}", path.display());
        self.w.flush().map_err(err)?;
        let mut r = BufReader::new(File::open(&path).map_err(err)?);
        let mut maps = [
            PsmMap::with_capacity(self.entries[0]),
            PsmMap::with_capacity(self.entries[1]),
        ];
        for _ in 0..self.entries[0] + self.entries[1] {
            let decoy = get_u8(&mut r).map_err(err)?;
            let key = get_str(&mut r).map_err(err)?;
            let p = decode(&mut r).map_err(err)?;
            let map = maps
                .get_mut(decoy as usize)
                .ok_or_else(|| format!("{}: bad entry class {decoy}", path.display()))?;
            map.insert(key, p);
        }
        let [targets, decoys] = maps;
        Ok((targets, decoys))
    }
}

fn put_str(b: &mut Vec<u8>, s: &str) {
    b.extend_from_slice(&(s.len() as u64).to_le_bytes());
    b.extend_from_slice(s.as_bytes());
}

fn put_opt(b: &mut Vec<u8>, x: Option<f64>) {
    match x {
        Some(v) => {
            b.push(1);
            b.extend_from_slice(&v.to_bits().to_le_bytes());
        }
        None => b.push(0),
    }
}

fn encode(b: &mut Vec<u8>, p: &PercolatorPsm) {
    let PercolatorPsm {
        psm_id,
        q_value,
        pooled_q_value,
        pep,
        score,
        peptide,
        proteins,
    } = p;
    put_str(b, psm_id);
    b.extend_from_slice(&q_value.to_bits().to_le_bytes());
    put_opt(b, *pooled_q_value);
    b.extend_from_slice(&pep.to_bits().to_le_bytes());
    put_opt(b, *score);
    put_str(b, peptide);
    put_str(b, proteins);
}

fn get_u8(r: &mut impl Read) -> std::io::Result<u8> {
    let mut x = [0u8; 1];
    r.read_exact(&mut x)?;
    Ok(x[0])
}

fn get_f64(r: &mut impl Read) -> std::io::Result<f64> {
    let mut x = [0u8; 8];
    r.read_exact(&mut x)?;
    Ok(f64::from_bits(u64::from_le_bytes(x)))
}

fn get_opt(r: &mut impl Read) -> std::io::Result<Option<f64>> {
    Ok(match get_u8(r)? {
        0 => None,
        _ => Some(get_f64(r)?),
    })
}

fn get_str(r: &mut impl Read) -> std::io::Result<String> {
    let mut n = [0u8; 8];
    r.read_exact(&mut n)?;
    let mut s = vec![0u8; u64::from_le_bytes(n) as usize];
    r.read_exact(&mut s)?;
    String::from_utf8(s).map_err(std::io::Error::other)
}

fn decode(r: &mut impl Read) -> std::io::Result<PercolatorPsm> {
    Ok(PercolatorPsm {
        psm_id: get_str(r)?,
        q_value: get_f64(r)?,
        pooled_q_value: get_opt(r)?,
        pep: get_f64(r)?,
        score: get_opt(r)?,
        peptide: get_str(r)?,
        proteins: get_str(r)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn psm(id: &str, q: f64, pooled: Option<f64>, score: Option<f64>) -> PercolatorPsm {
        PercolatorPsm {
            psm_id: id.to_string(),
            q_value: q,
            pooled_q_value: pooled,
            pep: q * 2.0,
            score,
            peptide: format!("PEP{id}K"),
            proteins: "sp|P1|A;sp|P2|B".to_string(),
        }
    }

    fn same(a: &PsmMap, b: &PsmMap) {
        assert_eq!(a.len(), b.len());
        for (k, x) in a {
            let y = &b[k];
            assert_eq!(x.psm_id, y.psm_id);
            assert_eq!(x.q_value.to_bits(), y.q_value.to_bits());
            assert_eq!(
                x.pooled_q_value.map(f64::to_bits),
                y.pooled_q_value.map(f64::to_bits)
            );
            assert_eq!(x.pep.to_bits(), y.pep.to_bits());
            assert_eq!(x.score.map(f64::to_bits), y.score.map(f64::to_bits));
            assert_eq!(x.peptide, y.peptide);
            assert_eq!(x.proteins, y.proteins);
        }
    }

    #[test]
    fn held_maps_read_back_as_the_extended_maps() {
        let dir = tempfile::tempdir().unwrap();
        let mut held = HeldPsms::create(dir.path()).unwrap();
        let (mut want_t, mut want_d) = (PsmMap::new(), PsmMap::new());
        for (run, n) in [("runA", 3), ("runB", 2)] {
            let t: PsmMap = (0..n)
                .map(|i| {
                    let id = format!("{run}_{i}");
                    let p = psm(
                        &id,
                        0.1 / (i + 1) as f64,
                        (i % 2 == 0).then_some(0.3),
                        Some(f64::NAN),
                    );
                    (id, p)
                })
                .collect();
            let d: PsmMap = [("d".to_string(), psm("d", 1.0, None, None))]
                .into_iter()
                .collect();
            want_t.extend(t.iter().map(|(id, p)| (format!("{run}\t{id}"), p.clone())));
            want_d.extend(d.iter().map(|(id, p)| (format!("{run}\t{id}"), p.clone())));
            held.push(run, t, d).unwrap();
        }
        let path = held.path.to_path_buf();
        let (t, d) = held.into_maps().unwrap();
        same(&want_t, &t);
        same(&want_d, &d);
        assert!(!path.exists());
    }
}
