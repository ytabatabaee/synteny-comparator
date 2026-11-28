# Worked example

The two synthetic block sets use human and mouse occurrences and a toy genome named `Ancestor`. The `.mapped.tsv` files contain simulated ancestral coordinates, so you can run the comparison without HAL:

```bash
synteny-comparator match \
  --left-mapped example/left_blocks.mapped.tsv \
  --right-mapped example/right_blocks.mapped.tsv \
  --left-label "Left example" --right-label "Right example" \
  -o demo/worked-example --open
```

Run this from the repository root. The map opens to a sequence overview. Choose `Anc3` and click `L2` to see how the two right blocks cover it.

| Relationship | Left | Right |
|---|---|---|
| One-to-one | L1 | R1 |
| Split | L2 | R2, R3 |
| Left only | L3 | |
| Right only | | R4 |

The raw-format inputs are `left_blocks.tsv` and `right_blocks.tsv`. The checked-in `results.*` tables show the results with default filters. For a larger interactive example with sequence lengths and a merge, run `synteny-comparator demo --open`. For your own alignment and input tables, see [Compare two block sets](../README.md#compare-two-block-sets).
