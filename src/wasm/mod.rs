//! The browser (WebAssembly) interface, used by sparrowhawk's Taxonomic ID tab. Only the ranking of
//! matches is also compiled natively, for its tests.

#[cfg(target_family = "wasm")]
pub(crate) mod fastx;
#[cfg(target_family = "wasm")]
pub(crate) mod logging;
#[cfg(target_family = "wasm")]
mod sketchlib_data;

#[cfg(target_family = "wasm")]
pub use sketchlib_data::{init_panic_hook, SketchlibData};

/// The matches in the first `nouts` rank groups, as (count, sample index, rank); tied counts share a
/// rank. `matches` must be sorted by count, descending.
fn select_ranked_matches(matches: &[(u32, usize)], nouts: usize) -> Vec<(u32, usize, usize)> {
    let mut selected = Vec::new();
    let mut current_rank = 0_usize;
    let mut previous_matches: Option<u32> = None;

    for (match_count, index) in matches.iter().copied() {
        if previous_matches.is_some_and(|prev| match_count != prev) {
            current_rank += 1;
        }
        previous_matches = Some(match_count);

        if current_rank >= nouts {
            break;
        }

        selected.push((match_count, index, current_rank));
    }

    selected
}

/// Keeps a proportion of a file's records, spread evenly and starting with the first: record `index`
/// (from 0) is kept when the number kept so far, `ceil((index + 1) * proportion)`, goes up at it. The
/// proportion is scaled to millionths once, so each record needs only exact integer arithmetic.
#[derive(Clone, Copy)]
pub(crate) struct RecordSampler {
    per_million: u64,
}

impl RecordSampler {
    const SCALE: u64 = 1_000_000;

    pub(crate) fn new(proportion: f64) -> Self {
        RecordSampler {
            per_million: (proportion * Self::SCALE as f64).round() as u64,
        }
    }

    /// Whether record `index` (from 0) is kept.
    pub(crate) fn keeps(self, index: usize) -> bool {
        let kept = |records: u64| (records * self.per_million).div_ceil(Self::SCALE);
        kept(index as u64 + 1) > kept(index as u64)
    }
}

#[cfg(test)]
mod tests {
    use super::{select_ranked_matches, RecordSampler};

    #[test]
    fn returns_only_requested_rank_groups_without_ties() {
        let matches = vec![(10, 0), (9, 1), (8, 2), (7, 3)];
        assert_eq!(
            select_ranked_matches(&matches, 3),
            vec![(10, 0, 0), (9, 1, 1), (8, 2, 2)]
        );
    }

    #[test]
    fn includes_all_entries_tied_at_first_rank() {
        let matches = vec![(10, 0), (10, 1), (9, 2), (8, 3), (7, 4)];
        assert_eq!(
            select_ranked_matches(&matches, 3),
            vec![(10, 0, 0), (10, 1, 0), (9, 2, 1), (8, 3, 2)]
        );
    }

    #[test]
    fn includes_all_entries_tied_at_later_ranks() {
        let matches = vec![(10, 0), (9, 1), (9, 2), (8, 3), (8, 4), (7, 5)];
        assert_eq!(
            select_ranked_matches(&matches, 3),
            vec![(10, 0, 0), (9, 1, 1), (9, 2, 1), (8, 3, 2), (8, 4, 2)]
        );
    }

    #[test]
    fn get_ani_three_excludes_internal_rank_three() {
        let matches = vec![(10, 0), (9, 1), (8, 2), (7, 3)];
        assert!(!select_ranked_matches(&matches, 3).contains(&(7, 3, 3)));
    }

    #[test]
    fn record_sampler_follows_the_proportion() {
        let kept = |p: f64, n: usize| {
            let sampler = RecordSampler::new(p);
            (0..n).filter(|&i| sampler.keeps(i)).collect::<Vec<_>>()
        };
        assert_eq!(kept(0.3, 1000).len(), 300);
        assert_eq!(kept(0.55, 1000).len(), 550);
        assert_eq!(kept(0.75, 1000).len(), 750);
        assert_eq!(kept(0.3, 10), [0, 3, 6]);
        assert_eq!(kept(0.5, 6), [0, 2, 4]);
    }
}
