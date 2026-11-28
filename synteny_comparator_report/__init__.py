"""Render a self-contained Synteny Comparator report."""
import json
from collections import defaultdict
from importlib.resources import files
from pathlib import Path


def write_report(path: Path, *, ancestor, labels, counts, footprints, family_rows,
                 relations, edges, chrom_sizes, correspondence, sequence_correspondence):
    by_chrom = defaultdict(lambda: [[], []])
    families = []
    for side, by_id in enumerate(footprints):
        relation_field = ("left_ids", "right_ids")[side]
        relationship_by_id = {
            block_id: row["relationship"]
            for row in relations for block_id in row[relation_field]
        }
        families.append({
            row["block_id"]: [relationship_by_id[row["block_id"]], row["consensus_bp"],
                              row["n_species"], row["n_occurrences"], row["unmapped_occurrences"],
                              row["duplicated_occurrences"], row["ambiguous_occurrences"]]
            for row in family_rows[side]
        })
        for block_id, extent in by_id.items():
            for chrom, runs in extent.items():
                by_chrom[chrom][side].extend((start, end, block_id) for start, end in runs)
    chromosomes = []
    for chrom in sorted(by_chrom.keys() | chrom_sizes.keys()):
        tracks = [sorted(runs) for runs in by_chrom[chrom]]
        observed_end = max((end for runs in tracks for _, end, _ in runs), default=0)
        chromosomes.append({
            "name": chrom,
            "length": chrom_sizes.get(chrom, observed_end),
            "known": chrom in chrom_sizes,
            "tracks": tracks,
            "correspondence": sequence_correspondence.get(chrom),
        })
    chromosomes.sort(key=lambda row: (-row["length"], row["name"]))

    payload = {
        "ancestor": ancestor,
        "labels": labels,
        "counts": counts,
        "correspondence": correspondence,
        "chromosomes": chromosomes,
        "families": families,
        "edges": [[e["left_block_id"], e["right_block_id"], e["intersection_bp"],
                   float(e["jaccard"]), float(e["left_coverage"]), float(e["right_coverage"]),
                   e["supporting_species"],
                   None if e["orientation_agreement"] == "NA" else float(e["orientation_agreement"])]
                  for e in edges],
    }
    # Block labels and sequence names are user data. Keep them inside JSON.
    embedded = json.dumps(payload, ensure_ascii=True, separators=(",", ":")).replace("<", "\\u003c")
    template = files(__package__).joinpath("report.html").read_text(encoding="utf-8")
    path.write_text(template.replace("/* REPORT_DATA */", embedded, 1), encoding="utf-8")
