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

#[cfg(test)]
mod tests {
    use super::select_ranked_matches;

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
}
