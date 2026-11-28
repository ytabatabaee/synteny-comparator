# Synteny Comparator

## Overview

Synteny Comparator compares two sets of synteny blocks on a shared reference. It finds overlaps even when the methods use different block IDs and produces an interactive chromosome map, pairwise scores, and a summary of one-to-one matches, splits, and merges. Use the built-in Cactus HAL liftover to project species intervals onto an ancestral genome, or compare block tables already expressed in shared coordinates.

![Visual inspector on Anc1 with block A2 selected, highlighting its counterparts B2 and B3 and showing their overlap, coverage, and Jaccard scores.](example/visual-inspector.png)

*In the built-in demo, Method A calls one block, A2, where Method B calls two, B2 and B3. Selecting A2 highlights the shared ancestral bases and shows a score for each pair.*

## Installation

Use Python 3.9 or newer. From the repository root, install and verify the command-line tool.

```bash
python3 -m pip install .
synteny-comparator --help
synteny-comparator self-test
```

For the built-in liftover, install the [HAL tools](https://github.com/ComparativeGenomicsToolkit/hal) and put `halLiftover` on your `PATH`. Add `halStats` to list genomes and retrieve sequence lengths. The built-in demo, self-test, and comparisons of already mapped tables run without HAL tools.

## Usage

### Compare two block sets

Provide two tab-separated block occurrence tables, a HAL alignment, and the name of the ancestral genome to use as the common reference. Use `genomes` to list the names and tree in the alignment.

```bash
synteny-comparator genomes --hal alignment.hal

synteny-comparator eval \
  --left method-a.tsv --right method-b.tsv \
  --hal alignment.hal --ancestor Ancestor \
  -o results/comparison --open
```

Replace `Ancestor` with the exact name in the HAL file. This command writes `results/comparison.map.html` and the comparison tables. The HTML report opens in a browser and can be shared as a single offline file.

| Option | Purpose |
| --- | --- |
| `-o`, `--output-prefix` | Set the prefix for output files. Defaults to `comparison`. |
| `--open` | Open the HTML report after the run. |
| `--left-label`, `--right-label` | Name the block sets in the report. Defaults to the input file stems. |
| `--keep-mapped` | Save the two lifted tables for reuse with `match`. |
| `--no-report` | Write TSV and JSON results only. |
| `--hal-liftover`, `--hal-stats` | Supply executable paths when the HAL tools are outside `PATH`. |
| `--min-intersection-bp`, `--min-jaccard` | Require a minimum number of shared bases or a minimum Jaccard score for each pair. |
| `--min-left-coverage`, `--min-right-coverage`, `--min-supporting-species` | Require coverage on either side or support from a minimum number of species. |

With the default filters, any positive overlap creates a match candidate. Run `synteny-comparator eval --help` for the full list of options.

### Input format

Each row describes one occurrence of a block. Repeat the `block_id` for other species or copies of the same block. The two input tables can use independent block IDs. Species and chromosome names must match the HAL alignment.

```tsv
block_id	species	chrom	start	end	strand
B1	human	chr1	1000	2000	+
B1	mouse	chr1	1100	2100	+
B2	human	chr3	5000	7000	-
```

Coordinates are zero-based and half-open. Use `+`, `-`, or `.` for unknown strand. Optional columns are `occurrence_id`, `copy_id`, and `status`. An explicit `occurrence_id` must be unique within the source TSV. In the mapped TSV, the ID can repeat when a single occurrence produces multiple ancestral runs.

### Reuse mapped tables

Use `match` when both block sets are already in the same reference coordinates. It accepts tables produced by `map`, `eval --keep-mapped`, or another workflow that produces the same mapped TSV columns. The `ancestor` column identifies the shared reference, which can also be an extant assembly.

```bash
synteny-comparator map --input method-a.tsv --hal alignment.hal --ancestor Ancestor \
  -o method-a.mapped.tsv
synteny-comparator map --input method-b.tsv --hal alignment.hal --ancestor Ancestor \
  -o method-b.mapped.tsv

synteny-comparator match --left-mapped method-a.mapped.tsv --right-mapped method-b.mapped.tsv \
  -o results/comparison --open
```

`match` accepts the same comparison filters as `eval`. To show full sequence lengths, pass `--chrom-sizes ancestor.sizes.tsv` with two headerless columns containing sequence name and length. You can generate this file with `halStats --chromSizes Ancestor alignment.hal`. The legacy `score` command compares mapped intervals with the same block ID within each species.

## Example

### Interactive demo

```bash
synteny-comparator demo --open
```

This writes `demo/comparison.map.html` using two synthetic block sets. In the sequence detail for **Anc1**, click **A2**, then **Zoom to block**, to reproduce the inspector shown above. The map highlights **B2** and **B3**, and the inspector shows their pairwise overlap with A2.

### Compare the bundled tables

From the repository root, run `match` on the two tables in the [worked example](example/README.md).

```bash
synteny-comparator match \
  --left-mapped example/left_blocks.mapped.tsv \
  --right-mapped example/right_blocks.mapped.tsv \
  -o demo/worked-example --open
```

Open `demo/worked-example.map.html` and choose **Anc3**. Block **L2** overlaps **R2** and **R3**. The example directory also contains the raw-format inputs and expected result tables.

## Output

| File suffix | Contents |
| --- | --- |
| `.map.html` | Interactive ancestral sequence overview, block tracks, and match inspector. |
| `.overlap_edges.tsv` | All left–right pairs passing the comparison filters. |
| `.block_matches.tsv` | Selected one-to-one pairs, including representatives of split and merge groups. |
| `.relationships.tsv` | One row per overlap group or unmatched block. The overlap column sums qualifying pair overlaps. |
| `.left_family_metrics.tsv`, `.right_family_metrics.tsv` | Block footprints, occurrence consistency, and mapping status counts. |
| `.summary.json` | Run settings, counts, whole-set agreement, and map location. |
| `.left_mapped.tsv`, `.right_mapped.tsv` | Source and ancestral intervals from `eval --keep-mapped`. Mapping status is estimated from the BED runs returned by HAL. |

### Read the map

- **Block-set agreement** shows the shared portion of the two sets' ancestral footprints. Use **Scope** to switch between all sequences and the selected sequence.
- **Ancestral sequence overview** shows the left set on the top track and the right set below it. Gray bars show sequence lengths when available. An asterisk marks an extent inferred from the last mapped base.
- **Sequence detail** aligns both tracks on the same axis. Hover for coordinates, zoom or enter a range, and click a block to inspect its counterparts. A block ID can label multiple runs when its footprint contains gaps.
- **Find a block** searches by ID across sequences. Use the relationship filter to focus on a group such as splits or merges. The inspector reports Jaccard, directional coverage, supporting species, and strand agreement for each qualifying pair.

### Interpret the scores

A block's **ancestral footprint** is the union of its mapped intervals. Each base counts once even when multiple species or copies map to it. **Jaccard** is shared bp divided by the bp covered by either side. **Coverage** is shared bp divided by the footprint of the chosen side. In the block-set agreement panel, the same calculations use the pooled footprints of both sets and include all mapped bases regardless of matching filters.

Two methods can cover the same bases while drawing different block boundaries. The **one-to-one** metric shows how much of the shared sequence falls within selected pairs. The assignment prioritizes total shared bp and uses a greedy approach for overlap groups with more than 20,000 possible pairings. The relationship table records the full overlap pattern, including splits, merges, and complex groups.

**Supporting species** counts species whose occurrences overlap across sets. **Strand agreement** uses same-species overlapping bases with a known, unambiguous strand on both sides. In the family metrics, `consensus_intervals` gives the union of mapped runs, and the legacy field `family_homology_purity` gives the fraction of occurrences that mapped.

## License

[MIT](LICENSE)
