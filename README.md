# HAL Site Evaluator

Compare two sets of synteny blocks on a shared ancestral genome. The evaluator uses a Cactus HAL alignment to put both sets on the same coordinates, then creates an interactive chromosome map and tables of overlaps, one-to-one matches, splits, and merges. Block IDs can differ between methods.

## Try the map first

Use Python 3.9 or newer. From this directory, run:

```bash
python3 hal_site_evaluator.py demo --open
```

The demo uses synthetic data and creates `demo/comparison.map.html`. Open that file directly if your browser does not launch. The HTML works offline and can be shared as a single file. For an installed command, run `python3 -m pip install -e .` in your Python environment, then use `hal-site-eval` in place of `python3 hal_site_evaluator.py`.

## Compare your own blocks

You need two block occurrence TSVs, a Cactus HAL file, and `halLiftover` from the HAL tools. If `halLiftover` is outside your `PATH`, pass `--hal-liftover /path/to/halLiftover`.

Check the genome names and tree, then choose the ancestor that should provide the coordinates for both sets. The `genomes` command uses `halStats`, which is part of the same HAL tools installation. Pass `--hal-stats /path/to/halStats` if needed.

```bash
hal-site-eval genomes --hal alignment.hal
hal-site-eval eval \
  --left method-a.tsv --right method-b.tsv \
  --hal alignment.hal --ancestor Ancestor \
  --left-label "Method A" --right-label "Method B" \
  -o results/comparison --open
```

Replace `Ancestor` with the exact genome name in your alignment. The example writes `results/comparison.map.html` and the tables beside it. The default output prefix is `comparison` in the current directory. Use a different prefix to keep multiple runs. Add `--keep-mapped` to save the ancestral TSVs for reuse.

### Input TSV

Use a tab-separated file with the six headers below. Each data row describes one occurrence of a block. Repeat the `block_id` for other species or copies belonging to that block. Species and chromosome names must match the HAL file. Coordinates are zero-based and half-open, so `1000` to `2000` covers 1,000 bases. Use `+`, `-`, or `.` for unknown strand.

```tsv
block_id	species	chrom	start	end	strand
B1	human	chr1	1000	2000	+
B1	mouse	chr1	1100	2100	+
B2	human	chr3	5000	7000	-
```

Optional columns are `occurrence_id`, `copy_id`, and `status`. If supplied, each `occurrence_id` must be unique within the input. The same occurrence ID can appear on multiple rows in the **mapped** TSV when liftover yields multiple runs. The mapped TSV records source and ancestral coordinates and a per-occurrence mapping status. Those statuses are estimates from the target BED runs that HAL returns. See the [worked example](example/README.md) for input and mapped tables.

## Read the map

- **Block-set agreement** shows Jaccard and how much of each set's footprint is covered by the other. It also shows how much shared sequence falls within selected one-to-one pairs. Use **Scope** to see these metrics for all sequences or the selected sequence.
- **Ancestral sequence overview** shows the left set on top and the right set below, on a common scale. Select a sequence to open its detailed tracks. When `halStats` is available, gray bars show full sequence lengths. Otherwise, the extent ends at the last mapped base and is marked with an asterisk.
- **Sequence detail** shows the merged runs of each block. Hover for coordinates, click a block to highlight its counterparts, and use zoom, drag, or **Go to range** to inspect the boundaries. Gaps between runs stay visible. When a block has separate runs, the same ID labels each run and selecting either one highlights the whole block.
- **Find a block** searches block IDs across sequences. The relationship filter applies to the map and table. Use **Include other sequences and unmapped blocks** to browse all records. Selecting a block shows coverage, Jaccard, supporting species, and strand agreement for each counterpart.

In a split, one left block overlaps several right blocks. A merge is the reverse. A complex component contains multiple blocks on both sides. These labels describe the pattern of qualifying overlaps. With the default filters, a single shared base creates an edge. If tiny overlaps connect adjacent blocks, try `--min-jaccard 0.1` or a suitable `--min-intersection-bp` for your data. Run `hal-site-eval eval --help` for coverage and species filters.

## Reuse mapped files

If you compare the same block set several times, lift it once with `map`, or reuse the two files from `eval --keep-mapped`.

```bash
hal-site-eval map --input method-a.tsv --hal alignment.hal --ancestor Ancestor -o method-a.mapped.tsv
hal-site-eval match --left-mapped method-a.mapped.tsv --right-mapped method-b.mapped.tsv \
  -o results/comparison --open
```

`match` works without HAL tools. To show full sequence extents when matching, provide `--chrom-sizes ancestor.sizes.tsv`. This is a headerless, two-column sequence name and length file, such as the output of `halStats --chromSizes Ancestor alignment.hal`. Both `eval` and `match` accept `--no-report` for table-only runs. The legacy `score` command compares matching block IDs within each species.

## Output files and metrics

| Suffix | Contents |
|---|---|
| `.map.html` | Interactive ancestral sequence map, block search, and match inspector |
| `.overlap_edges.tsv` | All left–right pairs passing the filters |
| `.block_matches.tsv` | One-to-one assignment selected from those pairs, including representatives of split and merge components |
| `.relationships.tsv` | One row per overlap component or unmatched block. The overlap column sums the qualifying pair overlaps. |
| `.left_family_metrics.tsv`, `.right_family_metrics.tsv` | Per-block footprint, occurrence consistency, and mapping status counts |
| `.summary.json` | Run settings, counts, whole-set agreement, and output map location |

A block's ancestral footprint is the union of its mapped intervals. **Coverage** divides shared ancestral bases by the footprint of the chosen side. **Jaccard** divides shared bases by the union of both footprints. Each ancestral base counts once per footprint even when several species or copies map there. **Supporting species** counts species whose occurrences overlap across the two sets. **Strand agreement** uses same-species overlapping bases with an unambiguous known strand on both sides and is reported as `NA` when none are available.

The agreement panel uses the union of all block footprints in each set. The Jaccard and directional coverage in this panel consider every mapped base, regardless of matching filters. Identical coverage gives a Jaccard of 1 even if one method splits a block. The one-to-one metric shows the fraction of shared bases accounted for by selected pairs, counting each base once.

The one-to-one assignment prioritizes total shared bases. It optimizes components with up to 20,000 possible left–right pairings and uses a greedy assignment for larger components. Use the overlap and relationship tables to see the full structure. In family metrics, `consensus_intervals` is the union of all mapped runs in the family. The legacy column `family_homology_purity` measures the fraction of occurrences with mapping.

Run `hal-site-eval self-test` to check the installation without HAL.

## License

MIT
