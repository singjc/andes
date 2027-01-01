//! The PSM queues the search keeps for the PIN: in memory, or, for a pooled DIA search whose
//! queues are only read to write the PIN and its fact rows, in a spill file on the temporary
//! directory, so the pass-1 pool does not stay in memory through the search.

use search::spill::QueueSpill;
use search::TopNQueue;

/// The search's PSM queues, one per spectrum in spectrum order. With a spill, every queue in
/// memory is an empty [`TopNQueue::unallocated`] placeholder and the PSMs are in the spill.
pub(crate) struct KeptQueues {
    queues: Vec<TopNQueue>,
    spill: Option<Spill>,
}

/// A spill file and the temporary directory that holds it (removed with it).
pub(crate) struct Spill {
    pub(crate) queues: QueueSpill,
    /// Spectra with at least one PSM.
    pub(crate) non_empty: usize,
    _dir: tempfile::TempDir,
}

impl KeptQueues {
    /// Queues held in memory.
    pub(crate) fn in_memory() -> Self {
        Self {
            queues: Vec::new(),
            spill: None,
        }
    }

    /// Queues spilled to a new directory in `scratch_dir`.
    pub(crate) fn spilling(scratch_dir: &std::path::Path) -> Result<Self, String> {
        let dir = super::scratch_tempdir("andes-pool-", scratch_dir)?;
        let path = dir.path().join("pass1.queues");
        let queues = QueueSpill::create(&path)
            .map_err(|e| format!("creating the pass-1 spill {}: {e}", path.display()))?;
        log::info!(
            "pass-1 PSM queues spill to {} while the search runs",
            path.display()
        );
        Ok(Self {
            queues: Vec::new(),
            spill: Some(Spill {
                queues,
                non_empty: 0,
                _dir: dir,
            }),
        })
    }

    /// Keeps the queues of the next `queues.len()` spectra.
    pub(crate) fn keep(&mut self, queues: Vec<TopNQueue>) -> Result<(), String> {
        match self.spill.as_mut() {
            None => self.queues.extend(queues),
            Some(s) => {
                debug_assert_eq!(s.queues.len(), self.queues.len());
                s.queues
                    .push_chunk(&queues)
                    .map_err(|e| format!("writing the pass-1 spill: {e}"))?;
                s.non_empty += queues.iter().filter(|q| !q.is_empty()).count();
                self.queues
                    .extend(queues.iter().map(|q| TopNQueue::unallocated(q.capacity())));
            }
        }
        Ok(())
    }

    /// The queues in memory and the spill, if any.
    pub(crate) fn into_parts(self) -> (Vec<TopNQueue>, Option<Spill>) {
        (self.queues, self.spill)
    }
}
