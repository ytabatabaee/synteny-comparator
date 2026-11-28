# Changelog

## 0.3.0

- Renamed the project to Synteny Comparator and the CLI to `synteny-comparator`.
- Added whole-set and per-sequence Jaccard, directional coverage, and shared bases accounted for by one-to-one matches to the map.
- Added a standalone interactive ancestral sequence map to `eval` and `match`, with a built-in `demo` and a HAL `genomes` command.
- Fixed double counting shared ancestral bases when multiple species or copies map to the same coordinates.
- Count supporting occurrences once and calculate strand agreement within species.
- Fixed consistency scores for blocks with no mapped occurrences and rejected mismatched ancestors in legacy scoring.
- Replaced the exponential exact assignment with a polynomial-time algorithm for moderate-sized components.
- Fixed dotted output prefixes and temporary input paths in evaluation summaries. Added input and threshold validation.

## 0.2.0

- Added copy-aware occurrence metadata and mapping status columns.
- Added label-independent `match` command with overlap graph, one-to-one
  summary matches, relationship classifications, family metrics, and JSON
  summary output.
- Preserved legacy `score`, mapped TSV loading, and `self-test` behavior.

## 0.1.0

- Initial run-length HAL ancestral-coordinate mapping and same-label scoring.
