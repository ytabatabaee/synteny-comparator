#!/usr/bin/env python3
"""Compare synteny block sets on a shared reference.

Coordinates are zero-based and half-open throughout.  The ``map`` command
batches records by species and calls ``halLiftover`` once per species.  The
``score`` command preserves the legacy same-label comparison, while ``match``
compares independently named block systems by overlap on their shared reference.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import webbrowser
import tempfile
from bisect import bisect_right
from collections import Counter, defaultdict, deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

from synteny_comparator_report import write_report

__version__ = "0.3.0"

FIELDS = ("block_id", "species", "chrom", "start", "end", "strand")
SOURCE_FIELDS = (
    "block_id", "occurrence_id", "species", "chrom", "start", "end", "strand",
    "copy_id", "status",
)
RUN_FIELDS = (
    "block_id", "species", "ancestor", "anc_chrom", "anc_start", "anc_end", "strand"
)
MAPPED_FIELDS = (
    "block_id", "occurrence_id", "species", "ancestor", "anc_chrom", "anc_start",
    "anc_end", "strand", "copy_id", "mapping_status", "source_status",
    "source_chrom", "source_start", "source_end", "source_strand",
    "source_length", "mapped_bp", "unique_bp", "duplicated_bp",
    "ambiguous_bp", "unmapped_bp",
)
STATUSES = {"unique", "duplicated", "ambiguous", "unmapped"}


@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int
    end: int
    strand: str = "."
    species: str = ""
    occurrence_id: str = ""
    status: str = "unique"

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass
class Occurrence:
    block_id: str
    occurrence_id: str
    species: str
    chrom: str
    start: int
    end: int
    strand: str
    copy_id: str = "1"
    status: str = "unspecified"

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass
class Family:
    block_id: str
    intervals: list[Interval] = field(default_factory=list)
    occurrence_ids: set[str] = field(default_factory=set)
    species: set[str] = field(default_factory=set)
    occurrence_status: dict[str, str] = field(default_factory=dict)


def read_tsv(path: Path, required: tuple[str, ...]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path}: duplicate column names")
        rows = []
        for row in reader:
            if None in row:
                raise ValueError(f"{path}:{reader.line_num}: more values than header columns")
            rows.append(row)
        return rows


def write_tsv(path: Path, fields: tuple[str, ...], rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def _stable_occurrence_id(row: dict[str, str], ordinal: int) -> str:
    payload = "\t".join(
        [row["block_id"], row["species"], row["chrom"], row["start"], row["end"], row["strand"], str(ordinal)]
    )
    digest = hashlib.sha1(payload.encode("utf-8")).hexdigest()[:12]
    return f'{row["block_id"]}:{row["species"]}:{digest}'


def parse_int(value: str, label: str, line_no: int | None = None) -> int:
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        prefix = f"line {line_no}: " if line_no else ""
        raise ValueError(f"{prefix}{label} must be an integer") from exc


def validate_source(rows: list[dict[str, str]]) -> list[Occurrence]:
    occurrences: list[Occurrence] = []
    seen_occurrences: set[str] = set()
    generated_counts: dict[tuple[str, str, str, str, str, str], int] = defaultdict(int)
    for line_no, row in enumerate(rows, 2):
        for field_name in FIELDS:
            if not row.get(field_name, ""):
                raise ValueError(f"line {line_no}: missing required value {field_name}")
        start = parse_int(row["start"], "start", line_no)
        end = parse_int(row["end"], "end", line_no)
        if start < 0 or end <= start:
            raise ValueError(f"line {line_no}: invalid interval [{start}, {end})")
        if any(char.isspace() for name in ("species", "chrom") for char in row[name]):
            raise ValueError(f"line {line_no}: species and chrom may not contain whitespace")
        if row["strand"] not in {"+", "-", "."}:
            raise ValueError(f"line {line_no}: strand must be +, -, or .")
        base_key = (
            row["block_id"], row["species"], row["chrom"], row["start"], row["end"], row["strand"]
        )
        generated_counts[base_key] += 1
        occurrence_id = (row.get("occurrence_id") or "").strip()
        if not occurrence_id:
            occurrence_id = _stable_occurrence_id(row, generated_counts[base_key])
        if occurrence_id in seen_occurrences:
            raise ValueError(f"line {line_no}: duplicate occurrence_id {occurrence_id!r}")
        seen_occurrences.add(occurrence_id)
        occurrences.append(Occurrence(
            block_id=row["block_id"], occurrence_id=occurrence_id, species=row["species"],
            chrom=row["chrom"], start=start, end=end, strand=row["strand"],
            copy_id=(row.get("copy_id") or "1"), status=(row.get("status") or "unspecified"),
        ))
    return occurrences


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    result: list[list[int]] = []
    for start, end in sorted(intervals):
        if not result or start > result[-1][1]:
            result.append([start, end])
        else:
            result[-1][1] = max(result[-1][1], end)
    return [(a, b) for a, b in result]


def interval_length(by_chrom: dict[str, list[tuple[int, int]]]) -> int:
    return sum(end - start for xs in by_chrom.values() for start, end in merge_intervals(xs))


def intersection_length(a: dict[str, list[tuple[int, int]]],
                        b: dict[str, list[tuple[int, int]]]) -> int:
    total = 0
    for chrom in a.keys() & b.keys():
        total += intersection_length_lists(a[chrom], b[chrom])
    return total


def intersection_length_lists(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    return sum(end - start for start, end in intersect_runs(merge_intervals(a), merge_intervals(b)))


def intersect_runs(xs: list[tuple[int, int]], ys: list[tuple[int, int]]):
    """Intersect two sorted, merged run lists."""
    i = j = 0
    while i < len(xs) and j < len(ys):
        start, end = max(xs[i][0], ys[j][0]), min(xs[i][1], ys[j][1])
        if start < end:
            yield start, end
        if xs[i][1] <= ys[j][1]:
            i += 1
        else:
            j += 1


def intervals_by_chrom(intervals: Iterable[Interval]) -> dict[str, list[tuple[int, int]]]:
    by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for interval in intervals:
        by_chrom[interval.chrom].append((interval.start, interval.end))
    return by_chrom


def classify_liftover_status(source: Occurrence, runs: list[Interval]) -> tuple[str, dict[str, int]]:
    source_len = source.length
    if not runs:
        return "unmapped", {
            "mapped_bp": 0, "unique_bp": 0, "duplicated_bp": 0,
            "ambiguous_bp": 0, "unmapped_bp": source_len,
        }
    mapped_bp = sum(run.length for run in runs)
    chroms = {run.chrom for run in runs}
    strands = {run.strand for run in runs if run.strand in {"+", "-"}}
    merged_bp = interval_length(intervals_by_chrom(runs))
    if len(chroms) > 1 or len(strands) > 1:
        status = "ambiguous"
    elif mapped_bp > source_len or mapped_bp > merged_bp:
        status = "duplicated"
    elif mapped_bp < source_len:
        status = "ambiguous"
    else:
        status = "unique"
    stats = {
        "mapped_bp": mapped_bp,
        "unique_bp": mapped_bp if status == "unique" else 0,
        "duplicated_bp": mapped_bp if status == "duplicated" else 0,
        "ambiguous_bp": mapped_bp if status == "ambiguous" else 0,
        "unmapped_bp": max(0, source_len - min(source_len, mapped_bp)),
    }
    return status, stats


def map_to_ancestor(input_tsv: Path, hal: Path, ancestor: str, output_tsv: Path,
                    hal_liftover: str) -> None:
    check_output_paths([input_tsv, hal], [output_tsv])
    rows = read_tsv(input_tsv, FIELDS)
    try:
        occurrences = validate_source(rows)
    except ValueError as exc:
        raise ValueError(f"{input_tsv}: {exc}") from exc
    by_species: dict[str, list[Occurrence]] = defaultdict(list)
    for occurrence in occurrences:
        by_species[occurrence.species].append(occurrence)

    if shutil.which(hal_liftover) is None:
        raise RuntimeError(f"cannot find {hal_liftover!r}; put halLiftover on PATH or pass --hal-liftover")

    mapped_rows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="synteny-comparator-") as tmp:
        tmpdir = Path(tmp)
        for batch, (species, species_occurrences) in enumerate(sorted(by_species.items())):
            source_bed = tmpdir / f"{batch}.source.bed"
            target_bed = tmpdir / f"{batch}.ancestor.bed"
            record_to_occurrence = {
                f"occurrence_{idx:012d}": occurrence
                for idx, occurrence in enumerate(species_occurrences, 1)
            }
            with source_bed.open("w") as handle:
                for record_id, occurrence in record_to_occurrence.items():
                    handle.write(
                        f"{occurrence.chrom}\t{occurrence.start}\t{occurrence.end}\t"
                        f"{record_id}\t0\t{occurrence.strand}\n"
                    )
            cmd = [hal_liftover, str(hal), species, str(source_bed), ancestor, str(target_bed)]
            completed = subprocess.run(cmd, text=True, capture_output=True)
            diagnostics = completed.stderr.strip()
            if completed.returncode:
                raise RuntimeError(
                    f"halLiftover failed for {species} (exit {completed.returncode}):\n{diagnostics}"
                )
            if any(message in diagnostics.lower() for message in ("unable to find sequence", "skipping interval")):
                raise RuntimeError(f"halLiftover rejected intervals for {species}:\n{diagnostics}")
            if diagnostics:
                print(f"halLiftover ({species}): {diagnostics}", file=sys.stderr)
            lifted: dict[str, list[Interval]] = defaultdict(list)
            if not target_bed.is_file():
                raise RuntimeError(f"halLiftover produced no output file for {species}")
            with target_bed.open() as handle:
                for line_no, line in enumerate(handle, 1):
                    if not line.strip() or line.startswith("#"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 4:
                        raise ValueError(f"{target_bed}:{line_no}: expected at least 4 BED columns")
                    record_id = cols[3]
                    if record_id not in record_to_occurrence:
                        raise ValueError(f"{target_bed}:{line_no}: unknown lifted record {record_id!r}")
                    start, end = int(cols[1]), int(cols[2])
                    if start < 0 or end <= start:
                        raise ValueError(f"{target_bed}:{line_no}: invalid mapped interval [{start}, {end})")
                    occurrence = record_to_occurrence[record_id]
                    lifted[record_id].append(Interval(
                        chrom=cols[0], start=start, end=end,
                        strand=cols[5] if len(cols) >= 6 else ".",
                        species=species, occurrence_id=occurrence.occurrence_id,
                    ))
            for record_id, occurrence in record_to_occurrence.items():
                runs = sorted(lifted.get(record_id, []), key=lambda x: (x.chrom, x.start, x.end, x.strand))
                status, stats = classify_liftover_status(occurrence, runs)
                if not runs:
                    mapped_rows.append(_mapped_row(occurrence, ancestor, "", "", "", ".", status, stats))
                for run in runs:
                    mapped_rows.append(_mapped_row(
                        occurrence, ancestor, run.chrom, run.start, run.end, run.strand, status, stats
                    ))
    write_tsv(output_tsv, MAPPED_FIELDS, mapped_rows)


def _mapped_row(occurrence: Occurrence, ancestor: str, anc_chrom: str, anc_start: int | str,
                anc_end: int | str, strand: str, mapping_status: str,
                stats: dict[str, int]) -> dict[str, object]:
    return {
        "block_id": occurrence.block_id, "occurrence_id": occurrence.occurrence_id,
        "species": occurrence.species, "ancestor": ancestor, "anc_chrom": anc_chrom,
        "anc_start": anc_start, "anc_end": anc_end, "strand": strand,
        "copy_id": occurrence.copy_id, "mapping_status": mapping_status,
        "source_status": occurrence.status, "source_chrom": occurrence.chrom,
        "source_start": occurrence.start, "source_end": occurrence.end,
        "source_strand": occurrence.strand, "source_length": occurrence.length,
        **stats,
    }


def load_runs(path: Path):
    rows = read_tsv(path, RUN_FIELDS)
    runs = defaultdict(lambda: defaultdict(list))
    strands = defaultdict(list)
    ancestor = read_ancestor(path, rows)
    for row in rows:
        if row.get("mapping_status") == "unmapped" or not row.get("anc_chrom"):
            continue
        key = (row["species"], row["block_id"])
        start, end = int(row["anc_start"]), int(row["anc_end"])
        if start < 0 or end <= start:
            raise ValueError(f"{path}: invalid mapped interval [{start}, {end})")
        runs[key][row["anc_chrom"]].append((start, end))
        if row["strand"] in {"+", "-"}:
            strands[key].append(row["strand"])
    return runs, strands, ancestor


def dominant_strand(values: list[str]) -> str:
    if not values:
        return "."
    plus, minus = values.count("+"), values.count("-")
    return "+" if plus > minus else "-" if minus > plus else "."


def score_runs(pred_path: Path, truth_path: Path, output_tsv: Path) -> dict[str, float | int | None]:
    pred, pred_strands, pred_ancestor = load_runs(pred_path)
    truth, truth_strands, truth_ancestor = load_runs(truth_path)
    shared_ancestor(pred_ancestor, truth_ancestor)
    check_output_paths([pred_path, truth_path], [output_tsv])
    keys = sorted(pred.keys() | truth.keys())
    output = []
    total_intersection = total_pred = total_truth = 0
    orientation_correct = orientation_total = 0
    for species, block_id in keys:
        key = (species, block_id)
        p, t = pred.get(key, {}), truth.get(key, {})
        p_len, t_len = interval_length(p), interval_length(t)
        inter = intersection_length(p, t)
        union = p_len + t_len - inter
        precision = inter / p_len if p_len else 0.0
        recall = inter / t_len if t_len else 0.0
        jaccard = inter / union if union else 1.0
        ps, ts = dominant_strand(pred_strands[key]), dominant_strand(truth_strands[key])
        orient = "NA"
        if ps != "." and ts != ".":
            orient = "1" if ps == ts else "0"
            orientation_correct += int(ps == ts)
            orientation_total += 1
        output.append({
            "block_id": block_id, "species": species, "pred_bp": p_len,
            "truth_bp": t_len, "intersection_bp": inter, "union_bp": union,
            "precision": f"{precision:.6f}", "recall": f"{recall:.6f}",
            "jaccard": f"{jaccard:.6f}", "orientation_correct": orient,
        })
        total_intersection += inter
        total_pred += p_len
        total_truth += t_len
    fields = ("block_id", "species", "pred_bp", "truth_bp", "intersection_bp", "union_bp",
              "precision", "recall", "jaccard", "orientation_correct")
    write_tsv(output_tsv, fields, output)
    total_union = total_pred + total_truth - total_intersection
    return {
        "n_occurrences": len(keys),
        "micro_precision": total_intersection / total_pred if total_pred else 0.0,
        "micro_recall": total_intersection / total_truth if total_truth else 0.0,
        "micro_jaccard": total_intersection / total_union if total_union else 1.0,
        "orientation_accuracy": orientation_correct / orientation_total if orientation_total else None,
        "orientation_n": orientation_total,
    }


def load_families(path: Path) -> tuple[dict[str, Family], str | None]:
    rows = read_tsv(path, RUN_FIELDS)
    families: dict[str, Family] = {}
    ancestor = read_ancestor(path, rows)
    occurrence_seen: dict[str, tuple[str, str, str]] = {}
    for line_no, row in enumerate(rows, 2):
        block_id = row["block_id"]
        species = row["species"]
        if not block_id or not species:
            raise ValueError(f"{path}:{line_no}: block_id and species are required")
        occurrence_id = row.get("occurrence_id") or _legacy_mapped_occurrence_id(row)
        status = row.get("mapping_status") or row.get("status") or "unique"
        if status not in STATUSES:
            status = "ambiguous"
        if not row.get("anc_chrom"):
            if row.get("anc_start") or row.get("anc_end"):
                raise ValueError(f"{path}:{line_no}: missing anc_chrom for mapped coordinates")
            status = "unmapped"
        identity = (block_id, species, status)
        if occurrence_seen.setdefault(occurrence_id, identity) != identity:
            raise ValueError(f"{path}:{line_no}: conflicting metadata for occurrence_id {occurrence_id!r}")
        family = families.setdefault(block_id, Family(block_id=block_id))
        family.occurrence_ids.add(occurrence_id)
        family.species.add(species)
        family.occurrence_status[occurrence_id] = status
        if status == "unmapped":
            continue
        start = parse_int(row["anc_start"], "anc_start", line_no)
        end = parse_int(row["anc_end"], "anc_end", line_no)
        if start < 0 or end <= start:
            raise ValueError(f"{path}: line {line_no}: invalid mapped interval [{start}, {end})")
        family.intervals.append(Interval(
            chrom=row["anc_chrom"], start=start, end=end, strand=row.get("strand") or ".",
            species=species, occurrence_id=occurrence_id, status=status,
        ))
    return families, ancestor


def _legacy_mapped_occurrence_id(row: dict[str, str]) -> str:
    payload = "\t".join([
        row["block_id"], row["species"], row.get("ancestor", ""), row.get("anc_chrom", ""),
        row.get("anc_start", ""), row.get("anc_end", ""), row.get("strand", "."),
    ])
    return f'{row["block_id"]}:{row["species"]}:{hashlib.sha1(payload.encode("utf-8")).hexdigest()[:12]}'


def read_ancestor(path: Path, rows: list[dict[str, str]]) -> str | None:
    ancestors = {row["ancestor"] for row in rows if row.get("ancestor")}
    if len(ancestors) > 1:
        raise ValueError(f"{path}: multiple ancestors found ({', '.join(sorted(ancestors))})")
    return next(iter(ancestors), None)


def shared_ancestor(left: str | None, right: str | None) -> str | None:
    if left and right and left != right:
        raise ValueError(f"inputs use different ancestors: {left!r} vs {right!r}")
    return left or right


def strand_runs(intervals: list[Interval]) -> dict[tuple[str, str], list[tuple[int, int]]]:
    """Return uniquely oriented spans, excluding positions with conflicting strands."""
    events: dict[str, dict[int, list[int]]] = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    for run in intervals:
        if run.strand in {"+", "-"}:
            index = int(run.strand == "-")
            events[run.chrom][run.start][index] += 1
            events[run.chrom][run.end][index] -= 1
    result: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for chrom, positions in events.items():
        plus = minus = 0
        previous = 0
        for position, (add_plus, add_minus) in sorted(positions.items()):
            if position > previous:
                if plus and not minus:
                    result[chrom, "+"].append((previous, position))
                elif minus and not plus:
                    result[chrom, "-"].append((previous, position))
            plus += add_plus
            minus += add_minus
            previous = position
    return result


def overlap_details(left: Family, right: Family,
                    shared: dict[str, list[tuple[int, int]]]) -> dict[str, object]:
    ends = {chrom: [end for _, end in runs] for chrom, runs in shared.items()}
    status_counts: Counter[str] = Counter()
    by_side = []
    for family in (left, right):
        occurrences: dict[str, str] = {}
        by_species: dict[str, list[Interval]] = defaultdict(list)
        for run in family.intervals:
            if run.chrom not in shared:
                continue
            index = bisect_right(ends[run.chrom], run.start)
            if index < len(ends[run.chrom]) and shared[run.chrom][index][0] < run.end:
                occurrences[run.occurrence_id] = run.status
                by_species[run.species].append(run)
        status_counts.update(occurrences.values())
        by_side.append(by_species)

    left_species, right_species = by_side
    supporting_species = orientation_same = orientation_total = 0
    for species in left_species.keys() & right_species.keys():
        left_runs, right_runs = left_species[species], right_species[species]
        if not intersection_length(intervals_by_chrom(left_runs), intervals_by_chrom(right_runs)):
            continue
        supporting_species += 1
        left_strands, right_strands = strand_runs(left_runs), strand_runs(right_runs)
        for (chrom, strand), runs in left_strands.items():
            same = intersection_length_lists(runs, right_strands.get((chrom, strand), []))
            opposite = "-" if strand == "+" else "+"
            different = intersection_length_lists(runs, right_strands.get((chrom, opposite), []))
            orientation_same += same
            orientation_total += same + different

    total_support = sum(status_counts.values())
    return {
        "supporting_species": supporting_species,
        "orientation_agreement": orientation_same / orientation_total if orientation_total else None,
        "fraction_unique_support": _ratio(status_counts["unique"], total_support),
        "fraction_duplicated_or_ambiguous": _ratio(
            status_counts["duplicated"] + status_counts["ambiguous"], total_support
        ),
    }


def candidate_edges(left: dict[str, Family], right: dict[str, Family],
                    thresholds: dict[str, float], footprints=None) -> list[dict[str, object]]:
    if footprints is None:
        footprints = tuple({key: consensus_intervals(family) for key, family in side.items()}
                           for side in (left, right))
    left_footprints, right_footprints = footprints
    left_len, right_len = (
        {key: sum(end - start for runs in extent.values() for start, end in runs)
         for key, extent in side.items()} for side in footprints
    )
    events: dict[str, list[tuple[int, bool, int, str]]] = defaultdict(list)
    for side, families in enumerate(footprints):
        for block_id, by_chrom in families.items():
            for chrom, runs in by_chrom.items():
                for start, end in runs:
                    events[chrom].extend(((start, True, side, block_id), (end, False, side, block_id)))

    pairs: set[tuple[str, str]] = set()
    for chrom_events in events.values():
        active: tuple[set[str], set[str]] = set(), set()
        for _, starts, side, block_id in sorted(chrom_events):
            if not starts:
                active[side].remove(block_id)
                continue
            if side == 0:
                pairs.update((block_id, other) for other in active[1])
            else:
                pairs.update((other, block_id) for other in active[0])
            active[side].add(block_id)

    edges = []
    for left_id, right_id in sorted(pairs):
        ls, rs = left_footprints[left_id], right_footprints[right_id]
        shared = {chrom: list(intersect_runs(ls[chrom], rs[chrom])) for chrom in ls.keys() & rs.keys()}
        inter = sum(end - start for runs in shared.values() for start, end in runs)
        l_len, r_len = left_len[left_id], right_len[right_id]
        union = l_len + r_len - inter
        jaccard, left_cov, right_cov = inter / union, inter / l_len, inter / r_len
        if (inter < thresholds["min_intersection_bp"] or jaccard < thresholds["min_jaccard"]
                or left_cov < thresholds["min_left_coverage"] or right_cov < thresholds["min_right_coverage"]):
            continue
        details = overlap_details(left[left_id], right[right_id], shared)
        if details["supporting_species"] < thresholds["min_supporting_species"]:
            continue
        edges.append({
            "left_block_id": left_id, "right_block_id": right_id,
            "left_bp": l_len, "right_bp": r_len, "intersection_bp": inter,
            "union_bp": union, "jaccard": f"{jaccard:.6f}",
            "left_coverage": f"{left_cov:.6f}", "right_coverage": f"{right_cov:.6f}",
            "orientation_agreement": _fmt_optional(details["orientation_agreement"]),
            "supporting_species": details["supporting_species"],
            "fraction_unique_support": f'{details["fraction_unique_support"]:.6f}',
            "fraction_duplicated_or_ambiguous": f'{details["fraction_duplicated_or_ambiguous"]:.6f}',
        })
    return edges


def _fmt_optional(value: object) -> str:
    return "NA" if value is None else f"{float(value):.6f}"


def connected_components(edges: list[dict[str, object]]) -> list[tuple[list[str], list[str], list[dict[str, object]]]]:
    left_to_right: dict[str, set[str]] = defaultdict(set)
    right_to_left: dict[str, set[str]] = defaultdict(set)
    edge_by_pair = {(e["left_block_id"], e["right_block_id"]): e for e in edges}
    for edge in edges:
        left_to_right[str(edge["left_block_id"])].add(str(edge["right_block_id"]))
        right_to_left[str(edge["right_block_id"])].add(str(edge["left_block_id"]))
    visited_left: set[str] = set()
    visited_right: set[str] = set()
    components = []
    for seed in sorted(left_to_right):
        if seed in visited_left:
            continue
        q = deque([("L", seed)])
        left_nodes: set[str] = set()
        right_nodes: set[str] = set()
        while q:
            side, node = q.popleft()
            if side == "L":
                if node in visited_left:
                    continue
                visited_left.add(node)
                left_nodes.add(node)
                for right_id in sorted(left_to_right[node]):
                    q.append(("R", right_id))
            else:
                if node in visited_right:
                    continue
                visited_right.add(node)
                right_nodes.add(node)
                for left_id in sorted(right_to_left[node]):
                    q.append(("L", left_id))
        component_edges = [
            edge_by_pair[(l_id, r_id)]
            for l_id in sorted(left_nodes)
            for r_id in sorted(left_to_right[l_id])
        ]
        components.append((sorted(left_nodes), sorted(right_nodes), component_edges))
    return components


def select_one_to_one(edges: list[dict[str, object]]) -> list[dict[str, object]]:
    selected: list[dict[str, object]] = []
    for left_nodes, right_nodes, component_edges in connected_components(edges):
        edge_by_pair = {(e["left_block_id"], e["right_block_id"]): e for e in component_edges}
        if len(left_nodes) * len(right_nodes) <= 20_000:
            selected_pairs = _exact_component_assignment(left_nodes, right_nodes, edge_by_pair)
        else:
            selected_pairs = _greedy_component_assignment(component_edges)
        for pair in selected_pairs:
            selected.append(edge_by_pair[pair])
    return sorted(selected, key=lambda e: (str(e["left_block_id"]), str(e["right_block_id"])))


def _exact_component_assignment(left_nodes: list[str], right_nodes: list[str],
                                edge_by_pair: dict[tuple[str, str], dict[str, object]]) -> list[tuple[str, str]]:
    if len(left_nodes) <= len(right_nodes):
        rows, cols, transposed = left_nodes, right_nodes, False
    else:
        rows, cols, transposed = right_nodes, left_nodes, True

    # Encode the three summed objectives in decreasing order of priority.
    scale = 1_000_000
    coverage_base = 2 * scale * len(rows) + 1
    overlap_base = (scale * len(rows) + 1) * coverage_base
    weights = []
    for row in rows:
        row_weights = []
        for col in cols:
            edge = edge_by_pair.get((col, row) if transposed else (row, col))
            if edge is None:
                row_weights.append(0)
                continue
            jaccard = round(float(edge["jaccard"]) * scale)
            coverage = sum(round(float(edge[key]) * scale) for key in ("left_coverage", "right_coverage"))
            row_weights.append(int(edge["intersection_bp"]) * overlap_base + jaccard * coverage_base + coverage)
        weights.append(row_weights)

    # Zero-weight cells can complete any partial matching because there are at
    # least as many columns as rows. Drop those cells after assigning the rows.
    assigned = maximum_weight_assignment(weights)
    return [(cols[j], rows[i]) if transposed else (rows[i], cols[j])
            for i, j in assigned if weights[i][j]]


def maximum_weight_assignment(weights: list[list[int]]) -> list[tuple[int, int]]:
    """Rectangular Hungarian algorithm, with one-based row and column indices internally."""
    n, m = len(weights), len(weights[0])
    row_price, col_price = [0] * (n + 1), [0] * (m + 1)
    owner = [0] * (m + 1)
    for row in range(1, n + 1):
        owner[0] = row
        previous = [0] * (m + 1)
        slack = [float("inf")] * (m + 1)
        seen = [False] * (m + 1)
        col = 0
        while True:
            seen[col] = True
            active_row = owner[col]
            delta, next_col = float("inf"), 0
            for candidate in range(1, m + 1):
                if seen[candidate]:
                    continue
                reduced = -weights[active_row - 1][candidate - 1] - row_price[active_row] - col_price[candidate]
                if reduced < slack[candidate]:
                    slack[candidate], previous[candidate] = reduced, col
                if slack[candidate] < delta:
                    delta, next_col = slack[candidate], candidate
            for candidate in range(m + 1):
                if seen[candidate]:
                    row_price[owner[candidate]] += delta
                    col_price[candidate] -= delta
                else:
                    slack[candidate] -= delta
            col = next_col
            if owner[col] == 0:
                break
        while col:
            prior = previous[col]
            owner[col] = owner[prior]
            col = prior
    return [(owner[col] - 1, col - 1) for col in range(1, m + 1) if owner[col]]


def _greedy_component_assignment(edges: list[dict[str, object]]) -> list[tuple[str, str]]:
    used_left: set[str] = set()
    used_right: set[str] = set()
    selected = []
    for edge in sorted(edges, key=lambda e: (-int(e["intersection_bp"]), -float(e["jaccard"]),
                                            str(e["left_block_id"]), str(e["right_block_id"]))):
        left_id, right_id = str(edge["left_block_id"]), str(edge["right_block_id"])
        if left_id in used_left or right_id in used_right:
            continue
        used_left.add(left_id)
        used_right.add(right_id)
        selected.append((left_id, right_id))
    return selected


def classify_relationships(left: dict[str, Family], right: dict[str, Family],
                           edges: list[dict[str, object]]) -> list[dict[str, object]]:
    rows = []
    seen_left: set[str] = set()
    seen_right: set[str] = set()
    for left_nodes, right_nodes, component_edges in connected_components(edges):
        seen_left.update(left_nodes)
        seen_right.update(right_nodes)
        if len(left_nodes) == 1 and len(right_nodes) == 1:
            rel = "one_to_one"
        elif len(left_nodes) == 1:
            rel = "split"
        elif len(right_nodes) == 1:
            rel = "merge"
        else:
            rel = "complex"
        rows.append({
            "relationship": rel,
            "left_block_ids": ",".join(left_nodes),
            "right_block_ids": ",".join(right_nodes),
            "left_ids": left_nodes,
            "right_ids": right_nodes,
            "n_left": len(left_nodes),
            "n_right": len(right_nodes),
            "n_edges": len(component_edges),
            "intersection_bp": sum(int(edge["intersection_bp"]) for edge in component_edges),
        })
    for left_id in sorted(set(left) - seen_left):
        rows.append({"relationship": "left_only", "left_block_ids": left_id, "right_block_ids": "",
                     "left_ids": [left_id], "right_ids": [], "n_left": 1, "n_right": 0, "n_edges": 0, "intersection_bp": 0})
    for right_id in sorted(set(right) - seen_right):
        rows.append({"relationship": "right_only", "left_block_ids": "", "right_block_ids": right_id,
                     "left_ids": [], "right_ids": [right_id], "n_left": 0, "n_right": 1, "n_edges": 0, "intersection_bp": 0})
    order = {"one_to_one": 0, "split": 1, "merge": 2, "complex": 3, "left_only": 4, "right_only": 5}
    return sorted(rows, key=lambda r: (order[str(r["relationship"])], str(r["left_block_ids"]), str(r["right_block_ids"])))


def consensus_intervals(family: Family) -> dict[str, list[tuple[int, int]]]:
    return {chrom: merge_intervals(runs) for chrom, runs in sorted(intervals_by_chrom(family.intervals).items())}


def family_metrics(families: dict[str, Family], consistency_threshold: float, footprints=None) -> list[dict[str, object]]:
    rows = []
    for block_id in sorted(families):
        family = families[block_id]
        consensus = footprints[block_id] if footprints is not None else consensus_intervals(family)
        consensus_bp = interval_length(consensus)
        status_counts = Counter(family.occurrence_status.values())
        occurrence_jaccards: list[float] = []
        occurrence_precisions: list[float] = []
        occurrence_recalls: list[float] = []
        orientation_values = [i.strand for i in family.intervals if i.strand in {"+", "-"}]
        dominant = dominant_strand(orientation_values)
        orientation_consistent = (
            sum(1 for s in orientation_values if s == dominant) / len(orientation_values)
            if orientation_values and dominant != "." else None
        )
        by_occ: dict[str, list[Interval]] = defaultdict(list)
        for interval in family.intervals:
            by_occ[interval.occurrence_id].append(interval)
        passing = 0
        for occurrence_id in sorted(family.occurrence_ids):
            occ_intervals = intervals_by_chrom(by_occ.get(occurrence_id, []))
            occ_bp = interval_length(occ_intervals)
            inter = intersection_length(occ_intervals, consensus)
            union = occ_bp + consensus_bp - inter
            precision = inter / occ_bp if occ_bp else 0.0
            recall = inter / consensus_bp if consensus_bp else 0.0
            jaccard = inter / union if union else 0.0
            occurrence_precisions.append(precision)
            occurrence_recalls.append(recall)
            occurrence_jaccards.append(jaccard)
            passing += int(occ_bp > 0 and jaccard >= consistency_threshold)
        mapped_occurrences = len([oid for oid in family.occurrence_ids if family.occurrence_status.get(oid) != "unmapped"])
        rows.append({
            "block_id": block_id,
            "n_occurrences": len(family.occurrence_ids),
            "n_species": len(family.species),
            "unique_occurrences": status_counts["unique"],
            "duplicated_occurrences": status_counts["duplicated"],
            "ambiguous_occurrences": status_counts["ambiguous"],
            "unmapped_occurrences": status_counts["unmapped"],
            "fraction_unique": _ratio(status_counts["unique"], len(family.occurrence_ids)),
            "fraction_duplicated": _ratio(status_counts["duplicated"], len(family.occurrence_ids)),
            "fraction_ambiguous": _ratio(status_counts["ambiguous"], len(family.occurrence_ids)),
            "fraction_unmapped": _ratio(status_counts["unmapped"], len(family.occurrence_ids)),
            "ancestral_chromosomes": ",".join(sorted(consensus)),
            "consensus_intervals": _encode_consensus(consensus),
            "consensus_bp": consensus_bp,
            "mean_occurrence_precision": f"{_mean(occurrence_precisions):.6f}",
            "mean_occurrence_recall": f"{_mean(occurrence_recalls):.6f}",
            "mean_occurrence_jaccard": f"{_mean(occurrence_jaccards):.6f}",
            "family_homology_purity": f"{mapped_occurrences / len(family.occurrence_ids):.6f}" if family.occurrence_ids else "0.000000",
            "orientation_consistency": _fmt_optional(orientation_consistent),
            "fraction_passing_consistency": f"{_ratio(passing, len(family.occurrence_ids)):.6f}",
        })
    return rows


def _ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


def _mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def _encode_consensus(consensus: dict[str, list[tuple[int, int]]]) -> str:
    parts = []
    for chrom in sorted(consensus):
        parts.extend(f"{chrom}:{start}-{end}" for start, end in consensus[chrom])
    return ",".join(parts)


EDGE_FIELDS = (
    "left_block_id", "right_block_id", "left_bp", "right_bp", "intersection_bp",
    "union_bp", "jaccard", "left_coverage", "right_coverage",
    "orientation_agreement", "supporting_species", "fraction_unique_support",
    "fraction_duplicated_or_ambiguous",
)
MATCH_FIELDS = EDGE_FIELDS
REL_FIELDS = (
    "relationship", "left_block_ids", "right_block_ids", "n_left", "n_right",
    "n_edges", "intersection_bp",
)
FAMILY_FIELDS = (
    "block_id", "n_occurrences", "n_species", "unique_occurrences",
    "duplicated_occurrences", "ambiguous_occurrences", "unmapped_occurrences",
    "fraction_unique", "fraction_duplicated", "fraction_ambiguous",
    "fraction_unmapped", "ancestral_chromosomes", "consensus_intervals",
    "consensus_bp", "mean_occurrence_precision", "mean_occurrence_recall",
    "mean_occurrence_jaccard", "family_homology_purity",
    "orientation_consistency", "fraction_passing_consistency",
)


OUTPUT_SUFFIXES = (
    "overlap_edges.tsv", "block_matches.tsv", "relationships.tsv",
    "left_family_metrics.tsv", "right_family_metrics.tsv", "summary.json",
)


def result_path(prefix: Path, suffix: str) -> Path:
    return prefix.with_name(f"{prefix.name}.{suffix}")


def check_output_paths(inputs: Iterable[Path], outputs: Iterable[Path]) -> None:
    input_paths = [path.resolve() for path in inputs]
    for path in outputs:
        resolved = path.resolve()
        if resolved in input_paths or (
            path.is_file() and any(source.is_file() and source.samefile(path) for source in input_paths)
        ):
            raise ValueError(f"output would overwrite an input: {path}")
        if path.is_dir():
            raise ValueError(f"output path is a directory: {path}")


def validate_thresholds(thresholds: dict[str, float], consistency: float) -> None:
    for key in ("min_jaccard", "min_left_coverage", "min_right_coverage"):
        if not 0 <= thresholds[key] <= 1:
            raise ValueError(f"--{key.replace('_', '-')} must be between 0 and 1")
    if not 0 <= consistency <= 1:
        raise ValueError("--consistency-threshold must be between 0 and 1")
    for key in ("min_intersection_bp", "min_supporting_species"):
        if thresholds[key] < 0:
            raise ValueError(f"--{key.replace('_', '-')} must be nonnegative")


def summarize_correspondence(footprints, matches):
    by_side = []
    for side in footprints:
        by_chrom = defaultdict(list)
        for extent in side.values():
            for chrom, runs in extent.items():
                by_chrom[chrom].extend(runs)
        by_side.append({chrom: merge_intervals(runs) for chrom, runs in by_chrom.items()})

    # Distinct pairs can overlap on the ancestor. Count each shared base once.
    selected_runs = defaultdict(list)
    for edge in matches:
        left = footprints[0][edge["left_block_id"]]
        right = footprints[1][edge["right_block_id"]]
        for chrom in left.keys() & right.keys():
            selected_runs[chrom].extend(intersect_runs(left[chrom], right[chrom]))

    left, right = by_side
    by_sequence = {}
    for chrom in sorted(left.keys() | right.keys()):
        left_runs, right_runs = left.get(chrom, []), right.get(chrom, [])
        by_sequence[chrom] = correspondence_values(
            sum(end - start for start, end in left_runs),
            sum(end - start for start, end in right_runs),
            sum(end - start for start, end in intersect_runs(left_runs, right_runs)),
            sum(end - start for start, end in merge_intervals(selected_runs.get(chrom, []))),
        )
    total = correspondence_values(*(sum(row[key] for row in by_sequence.values())
                                    for key in ("left_bp", "right_bp", "shared_bp", "one_to_one_bp")))
    return total, by_sequence


def correspondence_values(left_bp: int, right_bp: int, shared_bp: int, one_to_one_bp: int):
    union_bp = left_bp + right_bp - shared_bp
    return {
        "left_bp": left_bp,
        "right_bp": right_bp,
        "shared_bp": shared_bp,
        "union_bp": union_bp,
        "one_to_one_bp": one_to_one_bp,
        "jaccard": shared_bp / union_bp if union_bp else None,
        "left_coverage": shared_bp / left_bp if left_bp else None,
        "right_coverage": shared_bp / right_bp if right_bp else None,
        "one_to_one_shared_fraction": one_to_one_bp / shared_bp if shared_bp else None,
    }


def match_mapped(left_mapped: Path, right_mapped: Path, output_prefix: Path,
                 thresholds: dict[str, float], consistency_threshold: float = 0.5, *,
                 report: bool = True, labels: tuple[str, str] = ("Left", "Right"),
                 chrom_sizes: dict[str, int] | None = None,
                 origin: dict[str, str | None] | None = None,
                 reference_ancestor: str | None = None) -> dict[str, object]:
    validate_thresholds(thresholds, consistency_threshold)
    suffixes = (*OUTPUT_SUFFIXES, "map.html") if report else OUTPUT_SUFFIXES
    check_output_paths([left_mapped, right_mapped], [result_path(output_prefix, ext) for ext in suffixes])
    left, left_ancestor = load_families(left_mapped)
    right, right_ancestor = load_families(right_mapped)
    ancestor = shared_ancestor(shared_ancestor(left_ancestor, right_ancestor), reference_ancestor)
    footprints = tuple({key: consensus_intervals(family) for key, family in side.items()}
                       for side in (left, right))
    sizes = chrom_sizes or {}
    for side in footprints:
        for extent in side.values():
            for chrom in extent.keys() & sizes.keys():
                if extent[chrom][-1][1] > sizes[chrom]:
                    raise ValueError(f"mapped interval exceeds chromosome size for {chrom!r}")

    edges = candidate_edges(left, right, thresholds, footprints)
    matches = select_one_to_one(edges)
    relationships = classify_relationships(left, right, edges)
    correspondence, sequence_correspondence = summarize_correspondence(footprints, matches)
    metrics = tuple(family_metrics(side, consistency_threshold, extent)
                    for side, extent in zip((left, right), footprints))
    summary = {
        "package_version": __version__,
        "ancestor": ancestor,
        **(origin if origin is not None else {"left_mapped": str(left_mapped), "right_mapped": str(right_mapped)}),
        "labels": {"left": labels[0], "right": labels[1]},
        "thresholds": thresholds,
        "consistency_threshold": consistency_threshold,
        "correspondence": correspondence,
        "counts": {
            "left_families": len(left),
            "right_families": len(right),
            "overlap_edges": len(edges),
            "one_to_one_matches": len(matches),
            "relationships": Counter(row["relationship"] for row in relationships),
        },
    }
    if report:
        summary["map"] = str(result_path(output_prefix, "map.html"))

    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    # Build every artifact before replacing any existing result. Publish the summary last.
    with tempfile.TemporaryDirectory(prefix=".synteny-comparator-", dir=output_prefix.parent) as tmp:
        staging = Path(tmp)
        for suffix, fields, rows in zip(OUTPUT_SUFFIXES, (EDGE_FIELDS, MATCH_FIELDS, REL_FIELDS,
                                             FAMILY_FIELDS, FAMILY_FIELDS), (edges, matches, relationships, *metrics)):
            write_tsv(staging / suffix, fields, rows)
        if report:
            write_report(staging / "map.html", ancestor=ancestor, labels=labels, counts=summary["counts"],
                         footprints=footprints, family_rows=metrics, relations=relationships,
                         edges=edges, chrom_sizes=sizes, correspondence=correspondence,
                         sequence_correspondence=sequence_correspondence)
        (staging / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        for suffix in [item for item in suffixes if item != "summary.json"] + ["summary.json"]:
            (staging / suffix).replace(result_path(output_prefix, suffix))
    return summary


def parse_chrom_sizes(lines: Iterable[str], source: str) -> dict[str, int]:
    sizes = {}
    for line_no, line in enumerate(lines, 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        columns = line.split()
        if len(columns) != 2:
            raise ValueError(f"{source}:{line_no}: expected a sequence name and length")
        name, raw_size = columns
        size = parse_int(raw_size, f"{source}:{line_no}: length")
        if name in sizes or size <= 0:
            raise ValueError(f"{source}:{line_no}: duplicate sequence or nonpositive length for {name!r}")
        sizes[name] = size
    return sizes


def run_hal_stats(executable: str, hal: Path, *options: str) -> str:
    completed = subprocess.run([executable, *options, str(hal)], text=True, capture_output=True)
    if completed.returncode:
        raise RuntimeError(f"halStats failed (exit {completed.returncode}): {completed.stderr.strip()}")
    return completed.stdout


def get_chrom_sizes(args: argparse.Namespace) -> dict[str, int]:
    if args.chrom_sizes is not None:
        with args.chrom_sizes.open(encoding="utf-8-sig") as handle:
            return parse_chrom_sizes(handle, str(args.chrom_sizes))
    if args.command != "eval" or args.no_report:
        return {}
    executable = args.hal_stats
    if executable is None:
        liftover = shutil.which(args.hal_liftover)
        sibling = Path(liftover).with_name("halStats") if liftover else None
        executable = (shutil.which(str(sibling)) if sibling else None) or shutil.which("halStats")
    if executable is None:
        return {}
    try:
        return parse_chrom_sizes(run_hal_stats(executable, args.hal, "--chromSizes", args.ancestor).splitlines(),
                                 "halStats --chromSizes")
    except (OSError, RuntimeError, ValueError) as exc:
        if args.hal_stats is not None:
            raise
        print(f"Warning: {exc}. The map will use observed extents.", file=sys.stderr)
        return {}


def make_demo_tables(left: Path, right: Path) -> dict[str, int]:
    extents = (
        {"A1": [("Anc1", 3_000_000, 24_000_000), ("Anc1", 29_000_000, 44_000_000)],
         "A2": [("Anc1", 55_000_000, 91_000_000)],
         "A3": [("Anc2", 6_000_000, 26_000_000)], "A4": [("Anc2", 30_000_000, 48_000_000)],
         "A5": [("Anc3", 1_000_000, 16_000_000)], "A6": []},
        {"B1": [("Anc1", 5_000_000, 24_000_000), ("Anc1", 29_000_000, 43_000_000)],
         "B2": [("Anc1", 55_000_000, 70_000_000)], "B3": [("Anc1", 73_000_000, 89_000_000)],
         "B4": [("Anc2", 7_000_000, 45_000_000)], "B5": [("Anc3", 20_000_000, 33_000_000)]},
    )
    for path, side in zip((left, right), extents):
        write_tsv(path, MAPPED_FIELDS, (
            {"block_id": block_id, "occurrence_id": f"{block_id}:{species}", "species": species,
             "ancestor": "Demo ancestor", "anc_chrom": chrom, "anc_start": start, "anc_end": end,
             "mapping_status": "unique" if chrom else "unmapped",
             "strand": "-" if block_id == "B3" else "+"}
            for block_id, runs in side.items()
            for species in ("Species 1", "Species 2")
            for chrom, start, end in runs or [("", "", "")]
        ))
    return {"Anc1": 102_000_000, "Anc2": 65_000_000, "Anc3": 39_000_000}


def self_test() -> None:
    with tempfile.TemporaryDirectory(prefix="synteny-comparator-test-") as tmp:
        root = Path(tmp)
        pred = root / "pred.tsv"
        truth = root / "truth.tsv"
        out = root / "scores.tsv"
        common = {"block_id": "B1", "species": "eagle", "ancestor": "avianAnc",
                  "anc_chrom": "Anc4", "strand": "-"}
        write_tsv(pred, RUN_FIELDS, [
            {**common, "anc_start": "120", "anc_end": "200"},
            {**common, "anc_start": "250", "anc_end": "280"},
        ])
        write_tsv(truth, RUN_FIELDS, [
            {**common, "anc_start": "100", "anc_end": "200"},
            {**common, "anc_start": "250", "anc_end": "300"},
        ])
        summary = score_runs(pred, truth, out)
        assert abs(float(summary["micro_precision"]) - 1.0) < 1e-12
        assert abs(float(summary["micro_recall"]) - 110 / 150) < 1e-12
        assert abs(float(summary["micro_jaccard"]) - 110 / 150) < 1e-12
        assert summary["orientation_accuracy"] == 1.0

        left = root / "left.tsv"
        right = root / "right.tsv"
        write_tsv(left, MAPPED_FIELDS, [
            {"block_id": "L1", "occurrence_id": "lo1", "species": "eagle", "ancestor": "avianAnc",
             "anc_chrom": "Anc4", "anc_start": 100, "anc_end": 200, "strand": "+",
             "copy_id": "1", "mapping_status": "unique"},
        ])
        write_tsv(right, MAPPED_FIELDS, [
            {"block_id": "R9", "occurrence_id": "ro1", "species": "eagle", "ancestor": "avianAnc",
             "anc_chrom": "Anc4", "anc_start": 100, "anc_end": 200, "strand": "+",
             "copy_id": "1", "mapping_status": "unique"},
        ])
        summary = match_mapped(left, right, root / "match", default_thresholds())
        assert summary["counts"]["overlap_edges"] == 1
    print("SELF-TEST PASSED")


def default_thresholds() -> dict[str, float]:
    return {
        "min_intersection_bp": 1,
        "min_jaccard": 0.0,
        "min_left_coverage": 0.0,
        "min_right_coverage": 0.0,
        "min_supporting_species": 0,
    }


def add_output_options(command: argparse.ArgumentParser, default_prefix: str, *, thresholds: bool = True) -> None:
    command.add_argument("-o", "--output-prefix", type=Path, default=Path(default_prefix),
                         help=f"output prefix (default: {default_prefix})")
    command.add_argument("--open", action="store_true", help="open the HTML map in your browser")
    if thresholds:
        command.add_argument("--no-report", action="store_true", help="write the TSV and JSON results only")
        command.add_argument("--left-label", help="name shown for the left block set")
        command.add_argument("--right-label", help="name shown for the right block set")
        command.add_argument("--chrom-sizes", type=Path, metavar="TSV",
                             help="optional ancestral sequence names and lengths (two columns, no header)")
        filters = command.add_argument_group("comparison filters")
        filters.add_argument("--min-intersection-bp", type=int, default=1, help="minimum shared ancestral bp")
        filters.add_argument("--min-jaccard", type=float, default=0.0, help="minimum overlap / union (0–1)")
        filters.add_argument("--min-left-coverage", type=float, default=0.0, help="minimum left coverage (0–1)")
        filters.add_argument("--min-right-coverage", type=float, default=0.0, help="minimum right coverage (0–1)")
        filters.add_argument("--min-supporting-species", type=int, default=0,
                             help="minimum species with within-species overlap")
        filters.add_argument("--consistency-threshold", type=float, default=0.5,
                             help="occurrence-to-family Jaccard cutoff (default: 0.5)")


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Compare synteny blocks on a shared ancestral genome and explore the results in an HTML map.",
        epilog="Start with 'synteny-comparator demo --open'. Use 'synteny-comparator eval --help' for your own tables.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    ev = sub.add_parser("eval", help="lift two block tables to an ancestor, compare, and make the map")
    ev.add_argument("--left", type=Path, required=True, metavar="TSV", help="left block occurrence table")
    ev.add_argument("--right", type=Path, required=True, metavar="TSV", help="right block occurrence table")
    ev.add_argument("--hal", type=Path, required=True, metavar="FILE", help="Cactus HAL alignment")
    ev.add_argument("--ancestor", required=True, help="ancestral genome name in the HAL file")
    ev.add_argument("--hal-liftover", default="halLiftover", help="path or name of halLiftover")
    ev.add_argument("--hal-stats", help="optional path or name of halStats, used to read sequence lengths")
    ev.add_argument("--keep-mapped", action="store_true", help="save the two mapped TSVs for reuse")
    add_output_options(ev, "comparison")

    mt = sub.add_parser("match", help="compare already mapped block tables and make the map")
    mt.add_argument("--left-mapped", type=Path, required=True, metavar="TSV")
    mt.add_argument("--right-mapped", type=Path, required=True, metavar="TSV")
    add_output_options(mt, "comparison")

    demo = sub.add_parser("demo", help="make a sample comparison and map without HAL")
    add_output_options(demo, "demo/comparison", thresholds=False)

    genomes = sub.add_parser("genomes", help="show the genome names and tree in a HAL file")
    genomes.add_argument("--hal", type=Path, required=True, metavar="FILE")
    genomes.add_argument("--hal-stats", default="halStats", help="path or name of halStats")

    mapping = sub.add_parser("map", help="lift one block table and save mapped intervals for later comparisons")
    mapping.add_argument("--input", type=Path, required=True, metavar="TSV")
    mapping.add_argument("--hal", type=Path, required=True, metavar="FILE")
    mapping.add_argument("--ancestor", required=True)
    mapping.add_argument("-o", "--output", type=Path, required=True, metavar="TSV")
    mapping.add_argument("--hal-liftover", default="halLiftover")

    scoring = sub.add_parser("score", help="legacy same-ID comparison of two mapped tables")
    scoring.add_argument("--pred", type=Path, required=True, metavar="TSV")
    scoring.add_argument("--truth", type=Path, required=True, metavar="TSV")
    scoring.add_argument("-o", "--output", type=Path, required=True, metavar="TSV")
    sub.add_parser("self-test", help="check the installation and core scoring without HAL")
    return p


def compare_command(args: argparse.Namespace) -> dict[str, object]:
    if args.command == "demo":
        with tempfile.TemporaryDirectory(prefix="synteny-comparator-demo-") as tmp:
            left, right = Path(tmp) / "left.tsv", Path(tmp) / "right.tsv"
            return match_mapped(left, right, args.output_prefix, default_thresholds(),
                                labels=("Method A", "Method B"), chrom_sizes=make_demo_tables(left, right),
                                origin={"example": "Built-in synthetic block sets"})
    if args.open and args.no_report:
        raise ValueError("--open requires the HTML map")
    thresholds = {key: getattr(args, key) for key in default_thresholds()}
    validate_thresholds(thresholds, args.consistency_threshold)
    paths = (args.left, args.right) if args.command == "eval" else (args.left_mapped, args.right_mapped)
    labels = tuple(label or path.stem for label, path in zip((args.left_label, args.right_label), paths))
    options = dict(report=not args.no_report, labels=labels, chrom_sizes=get_chrom_sizes(args))
    input_paths = list(paths)
    if args.chrom_sizes is not None:
        input_paths.append(args.chrom_sizes)
    outputs = [result_path(args.output_prefix, ext) for ext in OUTPUT_SUFFIXES]
    if not args.no_report:
        outputs.append(result_path(args.output_prefix, "map.html"))
    if args.command == "match":
        check_output_paths(input_paths, outputs)
        return match_mapped(*paths, args.output_prefix, thresholds, args.consistency_threshold, **options)

    input_paths.append(args.hal)
    kept = tuple(result_path(args.output_prefix, f"{side}_mapped.tsv") for side in ("left", "right"))
    check_output_paths(input_paths, [*outputs, *kept] if args.keep_mapped else outputs)
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".synteny-comparator-map-", dir=args.output_prefix.parent) as tmp:
        mapped = Path(tmp) / "left.tsv", Path(tmp) / "right.tsv"
        for source, target in zip(paths, mapped):
            map_to_ancestor(source, args.hal, args.ancestor, target, args.hal_liftover)
        origin = {
            "left_input": str(paths[0]), "right_input": str(paths[1]), "hal": str(args.hal),
            "left_mapped": str(kept[0]) if args.keep_mapped else None,
            "right_mapped": str(kept[1]) if args.keep_mapped else None,
        }
        summary = match_mapped(*mapped, args.output_prefix, thresholds, args.consistency_threshold,
                               origin=origin, reference_ancestor=args.ancestor, **options)
        if args.keep_mapped:
            for source, target in zip(mapped, kept):
                source.replace(target)
        return summary


def main() -> int:
    command = parser()
    if len(sys.argv) == 1:
        command.print_help()
        return 0
    args = command.parse_args()
    try:
        if args.command in {"eval", "map", "genomes"} and not args.hal.is_file():
            raise ValueError(f"HAL file does not exist or is not a file: {args.hal}")
        if args.command in {"eval", "match", "demo"}:
            summary = compare_command(args)
            print(json.dumps(summary, indent=2, sort_keys=True))
            if "map" in summary:
                map_path = Path(summary["map"])
                print(f"Open the comparison map: {map_path}", file=sys.stderr)
                if args.open and not webbrowser.open(map_path.resolve().as_uri()):
                    print("Open that file manually in your browser.", file=sys.stderr)
        elif args.command == "map":
            map_to_ancestor(args.input, args.hal, args.ancestor, args.output, args.hal_liftover)
        elif args.command == "score":
            print(json.dumps(score_runs(args.pred, args.truth, args.output), indent=2, sort_keys=True))
        elif args.command == "genomes":
            if shutil.which(args.hal_stats) is None:
                raise RuntimeError("cannot find halStats; put it on PATH or pass --hal-stats")
            print("HAL genome tree")
            print(run_hal_stats(args.hal_stats, args.hal, "--tree").strip())
            print("\nGenome names")
            print("\n".join(run_hal_stats(args.hal_stats, args.hal, "--genomes").split()))
        elif args.command == "self-test":
            self_test()
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"synteny-comparator: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
