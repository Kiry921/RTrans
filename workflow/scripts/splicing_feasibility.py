#!/usr/bin/env python3
"""Feasibility validator for an optional alternative-splicing module (issue #25).

This is a **scoping artifact**, not a splicing pipeline.  It validates a small
deterministic fixture (or an identically structured user directory), checks
transcript/exon/junction identifier compatibility against an exon-level
annotation table, and computes a transparent cassette-exon PSI from junction
counts.  It never rounds fractional counts, never turns missing counts into
zero, and reports unsupported inputs through explicit diagnostic codes with
severity ``error`` (unsupported) or ``warning`` (computed with caveat).

The production decision and output contracts are documented in
``docs/feasibility/alternative_splicing.md``; the fixture is described in
``tests/fixtures/splicing/README.md``.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

SCHEMA_VERSION = 1
KIND = "rtrans_splicing_feasibility"

VERSION_SUFFIX_RE = re.compile(r"\.\d+$")

# Explicit diagnostic catalog.  Every code emitted by this validator is listed
# here; severities are fixed (errors block the feasibility contract, warnings
# are recorded caveats in the report).
DIAGNOSTIC_CATALOG: dict[str, dict[str, str]] = {
    "SPLICING_NO_SPLICE_INPUTS": {
        "severity": "error",
        "description": (
            "No exon, transcript or junction count matrix was found; gene-level "
            "counts (counts.dir/counts.table) cannot substitute for splice input."
        ),
    },
    "SPLICING_MISSING_ANNOTATION": {
        "severity": "error",
        "description": (
            "Exon/transcript annotation table (annotation_exons.tsv) is missing "
            "or unreadable; gene-level annotation.tsv cache is insufficient."
        ),
    },
    "SPLICING_MISSING_JUNCTION_ANNOTATION": {
        "severity": "error",
        "description": (
            "Junction annotation table (junctions.tsv) is missing or unreadable; "
            "junction identities cannot be checked against transcript structure."
        ),
    },
    "SPLICING_MISSING_JUNCTION_COUNTS": {
        "severity": "error",
        "description": (
            "Junction-spanning count matrix (junction_counts.tsv) is missing; "
            "PSI cannot be computed and no gene-level fallback is attempted."
        ),
    },
    "SPLICING_MISSING_EVENTS": {
        "severity": "error",
        "description": (
            "Splicing event definition table (events.tsv) is missing or "
            "unreadable; splice events cannot be evaluated."
        ),
    },
    "SPLICING_INVALID_TABLE": {
        "severity": "error",
        "description": (
            "Malformed TSV table: missing/duplicate columns, ragged rows, "
            "empty or duplicate feature IDs."
        ),
    },
    "SPLICING_INVALID_SAMPLES": {
        "severity": "error",
        "description": (
            "samples.tsv is missing required columns (sample_id, condition), "
            "has empty/duplicate sample IDs or empty condition labels."
        ),
    },
    "SPLICING_INSUFFICIENT_CONDITIONS": {
        "severity": "error",
        "description": (
            "Fewer than two conditions are declared; a splicing contrast "
            "cannot be defined."
        ),
    },
    "SPLICING_INSUFFICIENT_REPLICATES": {
        "severity": "error",
        "description": (
            "A condition has fewer than 2 replicate samples; descriptive PSI "
            "is not sufficient for inferential splicing testing."
        ),
    },
    "SPLICING_SAMPLE_MISMATCH": {
        "severity": "error",
        "description": (
            "Count-matrix sample columns do not match samples.tsv (missing, "
            "extra or duplicated sample columns); no silent sample dropping."
        ),
    },
    "SPLICING_INVALID_COUNTS": {
        "severity": "error",
        "description": (
            "Count values are non-numeric, NA/NaN/Inf, negative or non-finite; "
            "missing counts are never replaced by zero."
        ),
    },
    "SPLICING_NON_INTEGER_COUNTS": {
        "severity": "error",
        "description": (
            "Fractional (non-integer) count values are rejected explicitly; no "
            "silent rounding is performed (consistent with count_io.R)."
        ),
    },
    "SPLICING_ANNOTATION_INCONSISTENT": {
        "severity": "error",
        "description": (
            "Exon/transcript annotation is inconsistent: conflicting exon "
            "coordinates, non-contiguous exon_number, wrong strand/genomic "
            "order or conflicting gene assignment for one transcript."
        ),
    },
    "SPLICING_INVALID_JUNCTION": {
        "severity": "error",
        "description": (
            "Junction annotation is invalid: duplicate junction ID, unknown or "
            "cross-gene exon, non-monotonic strand order, or exon pair that is "
            "not adjacent in any annotated transcript."
        ),
    },
    "SPLICING_UNSUPPORTED_EVENT_TYPE": {
        "severity": "error",
        "description": (
            "Event type is not supported by the feasibility contract (only "
            "cassette_exon is evaluated here)."
        ),
    },
    "SPLICING_AMBIGUOUS_EVENT": {
        "severity": "error",
        "description": (
            "Event references unknown/disjoint junctions or has no supporting "
            "inclusion and/or skipping transcript structure in the annotation."
        ),
    },
    "SPLICING_ID_MISMATCH": {
        "severity": "error",
        "description": (
            "Feature IDs in a count matrix or junction/event table are absent "
            "from the exon/transcript annotation; IDs are not silently dropped."
        ),
    },
    "SPLICING_ID_VERSION_MISMATCH": {
        "severity": "error",
        "description": (
            "Feature IDs differ from the annotation only by an Ensembl-style "
            "'.N' version suffix; versions must be aligned explicitly."
        ),
    },
    "SPLICING_ZERO_DENOMINATOR": {
        "severity": "warning",
        "description": (
            "Inclusion + skipping junction counts sum to zero for an event "
            "sample; PSI is reported as explicit null/NA, never as 0."
        ),
    },
    # Reserved codes for the production optional module contract (documented in
    # docs/feasibility/alternative_splicing.md section 7.3).  The fixture
    # validator does not emit them because it does not resolve organism
    # profiles, transcriptomes or select production methods.
    "SPLICING_ORGANISM_ANNOTATION_UNAVAILABLE": {
        "severity": "error",
        "description": (
            "Reserved for the production module: organism profile has no "
            "exon/transcript-containing annotation (e.g. ensembl.source: none "
            "or custom GTF without exon rows); gene-level annotation.tsv/OrgDb "
            "is not a substitute."
        ),
    },
    "SPLICING_NO_TRANSCRIPTOME": {
        "severity": "error",
        "description": (
            "Reserved for the production module: selected transcript-based "
            "method requires a versioned/checksummed transcriptome FASTA, "
            "which is absent."
        ),
    },
    "SPLICING_UNSUPPORTED_METHOD": {
        "severity": "error",
        "description": (
            "Reserved for the production module: requested splicing method is "
            "not supported for the available input type or environment."
        ),
    },
}


def _diagnostic(diags: list, code: str, message: str, **details) -> dict:
    if code not in DIAGNOSTIC_CATALOG:  # pragma: no cover - programming guard
        raise KeyError(f"unknown splicing diagnostic code: {code}")
    entry = {
        "code": code,
        "severity": DIAGNOSTIC_CATALOG[code]["severity"],
        "message": message,
    }
    if details:
        entry["details"] = details
    diags.append(entry)
    return entry


def _read_tsv(path: Path):
    """Read a small TSV file strictly: unique header, rectangular rows."""
    if not path.is_file():
        raise FileNotFoundError(str(path))
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = [row for row in csv.reader(fh, delimiter="\t")
                if any(cell.strip() for cell in row)]
    if not rows:
        raise ValueError(f"{path.name} is empty")
    header = [cell.strip() for cell in rows[0]]
    if any(not h for h in header):
        raise ValueError(f"{path.name} has an empty column name")
    if len(set(header)) != len(header):
        raise ValueError(f"{path.name} has duplicate column names")
    data = []
    for line_no, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise ValueError(
                f"{path.name}:{line_no} has {len(row)} columns, "
                f"expected {len(header)}"
            )
        data.append({h: c.strip() for h, c in zip(header, row)})
    return header, data


def _require_columns(header, required, table, diags, code="SPLICING_INVALID_TABLE") -> bool:
    missing = [c for c in required if c not in header]
    if missing:
        _diagnostic(
            diags, code,
            f"{table} is missing required column(s): {', '.join(missing)}",
            table=table, missing_columns=missing,
        )
        return False
    return True


def _classify_id_mismatch(observed, expected):
    """Split unknown IDs into version-suffix mismatches vs plain mismatches."""
    expected = set(expected)
    unknown = sorted(set(observed) - expected)
    versioned = []
    plain = []
    expected_stripped = {VERSION_SUFFIX_RE.sub("", e) for e in expected}
    for obs in unknown:
        stripped = VERSION_SUFFIX_RE.sub("", obs)
        if stripped != obs and (stripped in expected or stripped in expected_stripped):
            versioned.append(obs)
        else:
            plain.append(obs)
    # Reverse direction: annotation IDs are versioned, matrix IDs stripped.
    stripped_observed = {VERSION_SUFFIX_RE.sub("", o) for o in observed}
    for exp in sorted(expected):
        stripped = VERSION_SUFFIX_RE.sub("", exp)
        if stripped != exp and stripped in stripped_observed and exp not in observed:
            versioned.append(exp)
    return versioned, plain


def _check_id_mismatch(observed, expected, label, diags, example_limit=10):
    """Emit explicit mismatch diagnostics; return True when compatible."""
    observed = list(observed)
    expected = set(expected)
    unknown = [o for o in observed if o not in expected]
    if not unknown:
        return True
    versioned, plain = _classify_id_mismatch(observed, expected)
    if versioned:
        _diagnostic(
            diags, "SPLICING_ID_VERSION_MISMATCH",
            f"{label}: {len(versioned)} ID(s) differ only by version suffix "
            f"(examples: {', '.join(versioned[:example_limit])}); align annotation "
            "and count identifiers explicitly instead of silently stripping.",
            table=label, n=len(versioned), examples=versioned[:example_limit],
        )
    if plain:
        _diagnostic(
            diags, "SPLICING_ID_MISMATCH",
            f"{label}: {len(plain)} ID(s) not found in annotation "
            f"(examples: {', '.join(plain[:example_limit])}).",
            table=label, n=len(plain), examples=plain[:example_limit],
        )
    return False


def _parse_samples(path: Path, diags):
    """Parse samples.tsv; return ordered sample IDs, labels, condition order/counts."""
    samples_order: list[str] = []
    sample_condition: dict[str, str] = {}
    if not path.is_file():
        _diagnostic(
            diags, "SPLICING_INVALID_SAMPLES",
            "Required samples.tsv is missing; sample/diagnostic contract cannot be checked.",
        )
        return samples_order, sample_condition, [], {}
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(diags, "SPLICING_INVALID_SAMPLES", f"Cannot read samples.tsv: {exc}")
        return samples_order, sample_condition, [], {}
    if not _require_columns(header, ["sample_id", "condition"], "samples.tsv",
                            diags, code="SPLICING_INVALID_SAMPLES"):
        return samples_order, sample_condition, [], {}
    seen = set()
    for row in rows:
        sid = row.get("sample_id", "").strip()
        cond = row.get("condition", "").strip()
        if not sid or not cond:
            _diagnostic(
                diags, "SPLICING_INVALID_SAMPLES",
                "samples.tsv has an empty sample_id or condition cell.",
            )
            continue
        if sid in seen:
            _diagnostic(
                diags, "SPLICING_INVALID_SAMPLES",
                f"Duplicate sample_id in samples.tsv: {sid}",
                sample_id=sid,
            )
            continue
        seen.add(sid)
        samples_order.append(sid)
        sample_condition[sid] = cond
    condition_order: list[str] = []
    condition_counts: dict[str, int] = {}
    for sid in samples_order:
        cond = sample_condition[sid]
        if cond not in condition_counts:
            condition_order.append(cond)
            condition_counts[cond] = 0
        condition_counts[cond] += 1
    if samples_order:
        if len(condition_order) < 2:
            _diagnostic(
                diags, "SPLICING_INSUFFICIENT_CONDITIONS",
                "samples.tsv declares fewer than two conditions: "
                f"{condition_order}.",
                conditions=condition_order,
            )
        else:
            low = {c: n for c, n in condition_counts.items() if n < 2}
            if low:
                _diagnostic(
                    diags, "SPLICING_INSUFFICIENT_REPLICATES",
                    "Every condition needs at least 2 replicates for the "
                    f"splicing feasibility contract; observed: {condition_counts}",
                    condition_counts=condition_counts, deficient=low,
                )
    return samples_order, sample_condition, condition_order, condition_counts


def _parse_annotation(path: Path, diags, exon_ids_out, transcript_ids_out, gene_ids_out):
    """Parse annotation_exons.tsv; return (exons, transcripts, adjacency)."""
    exons: dict[str, dict] = {}
    transcripts: dict[str, dict] = {}
    adjacency: dict[tuple[str, str, str], set[str]] = {}
    if not path.is_file():
        _diagnostic(
            diags, "SPLICING_MISSING_ANNOTATION",
            "Exon/transcript annotation annotation_exons.tsv is missing; "
            "gene-level annotation.tsv cache has no exon structure for splicing.",
        )
        return exons, transcripts, adjacency
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(diags, "SPLICING_MISSING_ANNOTATION",
                    f"Cannot read annotation_exons.tsv: {exc}")
        return exons, transcripts, adjacency
    required = ["transcript_id", "gene_id", "exon_id", "exon_number",
                "chromosome", "start", "end", "strand"]
    if not _require_columns(header, required, "annotation_exons.tsv", diags,
                            code="SPLICING_INVALID_TABLE"):
        return exons, transcripts, adjacency
    if not rows:
        _diagnostic(diags, "SPLICING_MISSING_ANNOTATION",
                    "annotation_exons.tsv has no exon rows.")
        return exons, transcripts, adjacency

    for row in rows:
        tid = row["transcript_id"]
        gid = row["gene_id"]
        eid = row["exon_id"]
        chrom = row["chromosome"]
        strand = row["strand"]
        if not all([tid, gid, eid, chrom, strand]):
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                "annotation_exons.tsv has an empty required field.",
                row=row,
            )
            continue
        if strand not in {"+", "-"}:
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Invalid strand {strand!r} for exon {eid} (expected '+' or '-').",
                exon_id=eid, strand=strand,
            )
            continue
        try:
            start = int(row["start"])
            end = int(row["end"])
            exon_number = int(row["exon_number"])
        except ValueError:
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Non-integer coordinates/exon_number for exon {eid}.",
                exon_id=eid,
            )
            continue
        if start <= 0 or end < start or exon_number < 1:
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Invalid coordinates/number for exon {eid}: "
                f"start={start}, end={end}, exon_number={exon_number}.",
                exon_id=eid,
            )
            continue
        exon_info = {
            "exon_id": eid, "gene_id": gid, "chromosome": chrom,
            "start": start, "end": end, "strand": strand,
        }
        if eid in exons:
            if exons[eid] != exon_info:
                _diagnostic(
                    diags, "SPLICING_ANNOTATION_INCONSISTENT",
                    f"Exon {eid} has conflicting coordinates/attributes across rows.",
                    exon_id=eid, first=exons[eid], conflicting=exon_info,
                )
                continue
        else:
            exons[eid] = exon_info
        tinfo = transcripts.setdefault(tid, {
            "transcript_id": tid, "gene_id": gid, "chromosome": chrom,
            "strand": strand, "exons": [], "_seen_numbers": set(),
            "_seen_exons": set(),
        })
        if (tinfo["gene_id"], tinfo["chromosome"], tinfo["strand"]) != (gid, chrom, strand):
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Transcript {tid} has conflicting gene/chromosome/strand rows.",
                transcript_id=tid,
            )
            continue
        if exon_number in tinfo["_seen_numbers"]:
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Transcript {tid} repeats exon_number {exon_number}.",
                transcript_id=tid, exon_number=exon_number,
            )
            continue
        if eid in tinfo["_seen_exons"]:
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Transcript {tid} repeats exon {eid}.",
                transcript_id=tid, exon_id=eid,
            )
            continue
        tinfo["_seen_numbers"].add(exon_number)
        tinfo["_seen_exons"].add(eid)
        tinfo["exons"].append((exon_number, eid))

    for tid, tinfo in transcripts.items():
        ordered = sorted(tinfo["exons"])
        numbers = [n for n, _ in ordered]
        if numbers != list(range(1, len(ordered) + 1)):
            _diagnostic(
                diags, "SPLICING_ANNOTATION_INCONSISTENT",
                f"Transcript {tid} exon_number values are not contiguous starting "
                f"at 1: {numbers}.",
                transcript_id=tid, exon_numbers=numbers,
            )
        tinfo["ordered_exons"] = [eid for _, eid in ordered]
        for prev_id, cur_id in zip(tinfo["ordered_exons"], tinfo["ordered_exons"][1:]):
            prev = exons.get(prev_id)
            cur = exons.get(cur_id)
            if prev is None or cur is None:
                continue
            if tinfo["strand"] == "+":
                ok = prev["end"] < cur["start"]
            else:
                ok = cur["end"] < prev["start"]
            if not ok:
                _diagnostic(
                    diags, "SPLICING_ANNOTATION_INCONSISTENT",
                    f"Transcript {tid} exons {prev_id}->{cur_id} are not in "
                    f"genomic order for strand {tinfo['strand']}.",
                    transcript_id=tid, upstream=prev_id, downstream=cur_id,
                )
        for prev_id, cur_id in zip(tinfo["ordered_exons"], tinfo["ordered_exons"][1:]):
            adjacency.setdefault((tinfo["gene_id"], prev_id, cur_id), set()).add(tid)
        del tinfo["_seen_numbers"]
        del tinfo["_seen_exons"]

    exon_ids_out.update(exons.keys())
    transcript_ids_out.update(transcripts.keys())
    gene_ids_out.update(t["gene_id"] for t in transcripts.values())
    return exons, transcripts, adjacency


def _parse_junctions(path: Path, diags, exons, adjacency):
    """Parse junctions.tsv; return (junctions, adjacency_including_pairs)."""
    junctions: dict[str, dict] = {}
    if not path.is_file():
        _diagnostic(
            diags, "SPLICING_MISSING_JUNCTION_ANNOTATION",
            "Junction annotation junctions.tsv is missing; junction count IDs "
            "cannot be validated against transcript structure.",
        )
        return junctions
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(diags, "SPLICING_MISSING_JUNCTION_ANNOTATION",
                    f"Cannot read junctions.tsv: {exc}")
        return junctions
    required = ["junction_id", "gene_id", "chromosome", "strand",
                "upstream_exon_id", "downstream_exon_id"]
    if not _require_columns(header, required, "junctions.tsv", diags):
        return junctions
    seen_pairs = {}
    for row in rows:
        jid = row["junction_id"]
        gid = row["gene_id"]
        chrom = row["chromosome"]
        strand = row["strand"]
        up = row["upstream_exon_id"]
        down = row["downstream_exon_id"]
        if not all([jid, gid, chrom, strand, up, down]):
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                "junctions.tsv has an empty required field.", row=row,
            )
            continue
        if jid in junctions:
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Duplicate junction_id in junctions.tsv: {jid}",
                junction_id=jid,
            )
            continue
        if strand not in {"+", "-"}:
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Invalid strand {strand!r} for junction {jid}.",
                junction_id=jid,
            )
            continue
        up_ex = exons.get(up)
        down_ex = exons.get(down)
        if up_ex is None or down_ex is None:
            _diagnostic(
                diags, "SPLICING_ID_MISMATCH",
                f"Junction {jid} references unknown exon(s): {up}, {down}.",
                junction_id=jid, upstream_exon_id=up, downstream_exon_id=down,
            )
            continue
        if any(x["gene_id"] != gid for x in (up_ex, down_ex)):
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Junction {jid} exon(s) do not belong to gene {gid}.",
                junction_id=jid,
            )
            continue
        if any(x["chromosome"] != chrom or x["strand"] != strand
               for x in (up_ex, down_ex)):
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Junction {jid} chromosome/strand disagrees with its exons.",
                junction_id=jid,
            )
            continue
        if (gid, up, down) not in adjacency:
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Junction {jid} ({up}->{down}) is not an adjacent exon pair "
                "in any annotated transcript for gene " + gid + ".",
                junction_id=jid, upstream_exon_id=up, downstream_exon_id=down,
            )
            continue
        if strand == "+":
            order_ok = up_ex["end"] < down_ex["start"]
        else:
            order_ok = down_ex["end"] < up_ex["start"]
        if not order_ok:
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Junction {jid} ({up}->{down}) is not ordered 5'->3' on strand {strand}.",
                junction_id=jid,
            )
            continue
        pair = (gid, up, down)
        if pair in seen_pairs:
            _diagnostic(
                diags, "SPLICING_INVALID_JUNCTION",
                f"Junctions {seen_pairs[pair]} and {jid} describe the same exon pair.",
                junction_id=jid, other_junction_id=seen_pairs[pair],
            )
            continue
        seen_pairs[pair] = jid
        junctions[jid] = {
            "junction_id": jid, "gene_id": gid, "chromosome": chrom,
            "strand": strand, "upstream_exon_id": up, "downstream_exon_id": down,
        }
    return junctions


def _parse_events(path: Path, diags, exons, transcripts, junctions):
    events: list[dict] = []
    if not path.is_file():
        _diagnostic(
            diags, "SPLICING_MISSING_EVENTS",
            "Event definition table events.tsv is missing; no splicing event "
            "can be evaluated.",
        )
        return events
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(diags, "SPLICING_MISSING_EVENTS", f"Cannot read events.tsv: {exc}")
        return events
    required = ["event_id", "gene_id", "event_type", "target_exon_id",
                "inclusion_junctions", "skipping_junctions"]
    if not _require_columns(header, required, "events.tsv", diags):
        return events

    def split_junctions(value: str) -> list[str]:
        return [x.strip() for x in value.split("|") if x.strip()]

    seen = set()
    for row in rows:
        eid = row["event_id"]
        gid = row["gene_id"]
        ev_type = row["event_type"]
        target = row["target_exon_id"]
        inc = split_junctions(row["inclusion_junctions"])
        skip = split_junctions(row["skipping_junctions"])
        if not eid or eid in seen:
            _diagnostic(
                diags, "SPLICING_INVALID_TABLE",
                f"events.tsv has an empty or duplicate event_id: {eid!r}",
                table="events.tsv", event_id=eid,
            )
            continue
        seen.add(eid)
        if ev_type != "cassette_exon":
            _diagnostic(
                diags, "SPLICING_UNSUPPORTED_EVENT_TYPE",
                f"Event {eid} has unsupported event_type {ev_type!r}; only "
                "'cassette_exon' is covered by this feasibility contract.",
                event_id=eid, event_type=ev_type,
            )
            continue
        target_exon = exons.get(target)
        if not gid or target_exon is None or target_exon["gene_id"] != gid:
            _diagnostic(
                diags, "SPLICING_AMBIGUOUS_EVENT",
                f"Event {eid} target exon {target!r} is not annotated for gene {gid!r}.",
                event_id=eid, target_exon_id=target, gene_id=gid,
            )
            continue
        if not inc or not skip:
            _diagnostic(
                diags, "SPLICING_AMBIGUOUS_EVENT",
                f"Event {eid} must list at least one inclusion and one skipping junction.",
                event_id=eid,
            )
            continue
        unknown = [j for j in inc + skip if j not in junctions]
        if unknown:
            _diagnostic(
                diags, "SPLICING_AMBIGUOUS_EVENT",
                f"Event {eid} references unknown junction(s): {', '.join(sorted(set(unknown)))}.",
                event_id=eid, unknown_junctions=sorted(set(unknown)),
            )
            continue
        if set(inc) & set(skip) or len(set(inc)) != len(inc) or len(set(skip)) != len(skip):
            _diagnostic(
                diags, "SPLICING_AMBIGUOUS_EVENT",
                f"Event {eid} has overlapping or duplicated inclusion/skipping junctions.",
                event_id=eid,
            )
            continue
        if any(junctions[j]["gene_id"] != gid for j in inc + skip):
            _diagnostic(
                diags, "SPLICING_AMBIGUOUS_EVENT",
                f"Event {eid} references junctions from another gene.",
                event_id=eid,
            )
            continue
        # Structural checks against annotated transcripts of this gene.
        gene_tids = [tid for tid, t in transcripts.items() if t["gene_id"] == gid]
        inc_pairs = [(junctions[j]["upstream_exon_id"],
                      junctions[j]["downstream_exon_id"]) for j in inc]
        skip_pairs = [(junctions[j]["upstream_exon_id"],
                       junctions[j]["downstream_exon_id"]) for j in skip]
        inclusion_supported = False
        for tid in gene_tids:
            t_exons = transcripts[tid]["ordered_exons"]
            if target not in t_exons:
                continue
            t_pairs = set(zip(t_exons, t_exons[1:]))
            if all(pair in t_pairs for pair in inc_pairs):
                inclusion_supported = True
                break
        skipping_supported = False
        for tid in gene_tids:
            t_exons = transcripts[tid]["ordered_exons"]
            if target in t_exons:
                continue
            t_pairs = set(zip(t_exons, t_exons[1:]))
            if all(pair in t_pairs for pair in skip_pairs):
                skipping_supported = True
                break
        if not (inclusion_supported and skipping_supported):
            _diagnostic(
                diags, "SPLICING_AMBIGUOUS_EVENT",
                f"Event {eid} lacks supporting inclusion and/or skipping transcript "
                "structure in annotation_exons.tsv.",
                event_id=eid,
                inclusion_supported=inclusion_supported,
                skipping_supported=skipping_supported,
            )
            continue
        events.append({
            "event_id": eid,
            "gene_id": gid,
            "event_type": ev_type,
            "target_exon_id": target,
            "inclusion_junctions": inc,
            "skipping_junctions": skip,
        })
    return events


def _parse_count_matrix(path: Path, name: str, diags, samples_order,
                        expected_ids_fn, id_label):
    """Strictly parse one count matrix; return (matrix, shape, sample_columns)."""
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(diags, "SPLICING_INVALID_TABLE", f"Cannot read {name}: {exc}",
                    table=name)
        return None, None, []
    if not header or header[0] != "feature_id":
        _diagnostic(
            diags, "SPLICING_INVALID_TABLE",
            f"{name} must have 'feature_id' as its first column; got {header[:1]!r}.",
            table=name,
        )
        return None, None, []
    sample_cols = header[1:]
    dup_cols = sorted({c for c in sample_cols if sample_cols.count(c) > 1})
    if dup_cols:
        _diagnostic(
            diags, "SPLICING_SAMPLE_MISMATCH",
            f"{name} has duplicated sample column(s): {', '.join(dup_cols)}",
            table=name, duplicated=dup_cols,
        )
    missing_samples = [s for s in samples_order if s not in sample_cols]
    extra_samples = [s for s in sample_cols if s not in set(samples_order)]
    if missing_samples or extra_samples:
        _diagnostic(
            diags, "SPLICING_SAMPLE_MISMATCH",
            f"{name} sample columns do not match samples.tsv "
            f"(missing={missing_samples}, extra={extra_samples}).",
            table=name, missing=missing_samples, extra=extra_samples,
        )

    matrix: dict[str, dict[str, float]] = {}
    ids: list[str] = []
    invalid_count = 0
    invalid_examples = []
    fractional_count = 0
    fractional_examples = []
    for row in rows:
        fid = row.get("feature_id", "").strip()
        if not fid or fid in matrix:
            _diagnostic(
                diags, "SPLICING_INVALID_TABLE",
                f"{name} has an empty or duplicate feature_id: {fid!r}",
                table=name, feature_id=fid,
            )
            continue
        ids.append(fid)
        values: dict[str, float] = {}
        for s in sample_cols:
            raw = row.get(s, "").strip()
            if raw == "" or raw.upper() in {"NA", "NAN", "NULL"}:
                invalid_count += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append({"feature_id": fid, "sample": s,
                                             "value": raw})
                continue
            try:
                val = float(raw)
            except ValueError:
                invalid_count += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append({"feature_id": fid, "sample": s,
                                             "value": raw})
                continue
            if not math.isfinite(val) or val < 0:
                invalid_count += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append({"feature_id": fid, "sample": s,
                                             "value": raw})
                continue
            if abs(val - round(val)) > 1e-8:
                fractional_count += 1
                if len(fractional_examples) < 10:
                    fractional_examples.append({"feature_id": fid, "sample": s,
                                                "value": raw})
            values[s] = val
        matrix[fid] = values

    if invalid_count:
        _diagnostic(
            diags, "SPLICING_INVALID_COUNTS",
            f"{name}: {invalid_count} invalid/missing/negative/non-finite count "
            "value(s); missing counts are never replaced by zero.",
            table=name, n_values=invalid_count, examples=invalid_examples,
        )
    if fractional_count:
        _diagnostic(
            diags, "SPLICING_NON_INTEGER_COUNTS",
            f"{name}: {fractional_count} fractional count value(s) rejected "
            "(no silent rounding).",
            table=name, n_values=fractional_count, examples=fractional_examples,
        )
    expected = expected_ids_fn()
    if expected is not None:
        _check_id_mismatch(ids, expected, name, diags)
    shape = {"n_features": len(ids), "n_samples": len(sample_cols),
             "sample_columns": sample_cols}
    return matrix, shape, sample_cols


def _mean_or_none(values):
    vals = [v for v in values if v is not None]
    if not vals:
        return None
    return sum(vals) / len(vals)


def validate_splicing_fixture(input_dir, *, expected_fixture: bool = True) -> dict:
    """Validate a splicing feasibility directory and compute cassette-exon PSI.

    Parameters
    ----------
    input_dir : str | Path
        Directory following the fixture contract (see
        ``tests/fixtures/splicing/README.md``).
    expected_fixture : bool
        Kept for API symmetry/documentation; the validator always enforces the
        same explicit contract regardless of directory name.

    Returns
    -------
    dict
        JSON-serializable report.  ``status`` is ``"error"`` if any error
        diagnostic was emitted, else ``"warning"`` if warnings exist, else
        ``"ok"``.
    """
    del expected_fixture  # contract is identical for fixtures and user inputs
    base = Path(input_dir)
    diags: list[dict] = []

    samples_path = base / "samples.tsv"
    samples_order, sample_condition, condition_order, condition_counts = _parse_samples(
        samples_path, diags
    )

    exon_ids: set[str] = set()
    transcript_ids: set[str] = set()
    gene_ids: set[str] = set()
    exons, transcripts, adjacency = _parse_annotation(
        base / "annotation_exons.tsv", diags,
        exon_ids, transcript_ids, gene_ids,
    )
    junctions = _parse_junctions(
        base / "junctions.tsv", diags, exons, adjacency
    )
    events = _parse_events(
        base / "events.tsv", diags, exons, transcripts, junctions
    )

    matrix_specs = [
        ("exon_counts.tsv", "exon", lambda: exon_ids),
        ("transcript_counts.tsv", "transcript", lambda: transcript_ids),
        ("junction_counts.tsv", "junction", lambda: set(junctions.keys())),
    ]
    matrices: dict[str, dict] = {}
    shapes: dict[str, dict] = {}
    present: list[str] = []
    for fname, id_label, expected_fn in matrix_specs:
        path = base / fname
        if not path.is_file():
            continue
        matrix, shape, _cols = _parse_count_matrix(
            path, fname, diags, samples_order, expected_fn, id_label
        )
        present.append(fname)
        if matrix is not None:
            matrices[fname] = matrix
            shapes[fname] = shape

    if not present:
        _diagnostic(
            diags, "SPLICING_NO_SPLICE_INPUTS",
            "No exon_counts.tsv, transcript_counts.tsv or junction_counts.tsv "
            "was found; gene-level counts cannot be used as a fallback.",
            expected_any=["exon_counts.tsv", "transcript_counts.tsv",
                          "junction_counts.tsv"],
        )
    if "junction_counts.tsv" not in present:
        _diagnostic(
            diags, "SPLICING_MISSING_JUNCTION_COUNTS",
            "junction_counts.tsv is required for junction-based PSI; no exon- or "
            "transcript-level fallback is silently substituted.",
        )

    # ---- Cassette-exon PSI from junction counts -----------------------------
    event_results: dict[str, dict] = {}
    junction_matrix = matrices.get("junction_counts.tsv")
    # Never derive PSI from a matrix/annotation that failed validation (e.g.
    # a partially parsed invalid-count row); errors confined to optional
    # exon/transcript matrices do not invalidate junction counts.
    psi_blocked_by_error = any(
        d["severity"] == "error"
        and d.get("details", {}).get("table") not in
        {"exon_counts.tsv", "transcript_counts.tsv"}
        for d in diags
    )
    if junction_matrix is not None and events and not psi_blocked_by_error:
        reference_condition = condition_order[0] if len(condition_order) == 2 else None
        comparison_condition = condition_order[1] if len(condition_order) == 2 else None
        for event in events:
            eid = event["event_id"]
            inc_reads: dict[str, float | None] = {}
            skip_reads: dict[str, float | None] = {}
            psi: dict[str, float | None] = {}
            zero_denom_samples: list[str] = []
            for sid in samples_order:
                inc_vals = []
                for jid in event["inclusion_junctions"]:
                    vals = junction_matrix.get(jid, {})
                    if sid not in vals:
                        inc_vals = []
                        break
                    inc_vals.append(vals[sid])
                skip_vals = []
                for jid in event["skipping_junctions"]:
                    vals = junction_matrix.get(jid, {})
                    if sid not in vals:
                        skip_vals = []
                        break
                    skip_vals.append(vals[sid])
                if not inc_vals and not skip_vals:
                    inc_total = None
                    skip_total = None
                    psi_val = None
                else:
                    inc_total = sum(inc_vals) if inc_vals else None
                    skip_total = sum(skip_vals) if skip_vals else None
                    denominator = (inc_total or 0.0) + (skip_total or 0.0)
                    if denominator > 0:
                        psi_val = (inc_total or 0.0) / denominator
                    else:
                        psi_val = None
                        zero_denom_samples.append(sid)
                inc_reads[sid] = inc_total
                skip_reads[sid] = skip_total
                psi[sid] = psi_val
            if zero_denom_samples:
                _diagnostic(
                    diags, "SPLICING_ZERO_DENOMINATOR",
                    f"Event {eid}: inclusion+skipping junction counts are 0 for "
                    f"sample(s) {', '.join(zero_denom_samples)}; PSI is explicit "
                    "null/NA, not 0.",
                    event_id=eid, samples=zero_denom_samples,
                )
            mean_by_condition: dict[str, float | None] = {}
            for cond in condition_order:
                cond_samples = [s for s in samples_order
                                if sample_condition.get(s) == cond]
                mean_by_condition[cond] = _mean_or_none(psi[s] for s in cond_samples)
            delta_psi = None
            if (reference_condition is not None and comparison_condition is not None
                    and mean_by_condition.get(reference_condition) is not None
                    and mean_by_condition.get(comparison_condition) is not None):
                delta_psi = (mean_by_condition[comparison_condition]
                             - mean_by_condition[reference_condition])
            event_results[eid] = {
                "event_id": eid,
                "gene_id": event["gene_id"],
                "event_type": event["event_type"],
                "target_exon_id": event["target_exon_id"],
                "inclusion_junctions": list(event["inclusion_junctions"]),
                "skipping_junctions": list(event["skipping_junctions"]),
                "inclusion_reads": inc_reads,
                "skipping_reads": skip_reads,
                "psi": psi,
                "mean_psi_by_condition": mean_by_condition,
                "reference_condition": reference_condition,
                "comparison_condition": comparison_condition,
                "delta_psi": delta_psi,
            }

    errors = [d for d in diags if d["severity"] == "error"]
    warnings = [d for d in diags if d["severity"] == "warning"]
    status = "error" if errors else ("warning" if warnings else "ok")
    return {
        "schema_version": SCHEMA_VERSION,
        "kind": KIND,
        "status": status,
        "diagnostics": diags,
        "summary": {
            "n_errors": len(errors),
            "n_warnings": len(warnings),
            "n_samples": len(samples_order),
            "n_conditions": len(condition_order),
            "n_genes": len(gene_ids),
            "n_transcripts": len(transcript_ids),
            "n_exons": len(exon_ids),
            "n_junctions": len(junctions),
            "n_events": len(events),
            "matrices_present": present,
            "psi_computed": bool(event_results),
            "psi_available": bool(event_results),
        },
        "samples": {
            "sample_ids": samples_order,
            "condition_by_sample": sample_condition,
            "condition_order": condition_order,
            "condition_counts": condition_counts,
        },
        "annotation": {
            "n_genes": len(gene_ids),
            "n_transcripts": len(transcript_ids),
            "n_exons": len(exon_ids),
            "n_junctions": len(junctions),
        },
        "matrices": {"present": present, "shapes": shapes},
        "events": event_results,
        "policy": {
            "counts": "non-negative integers; fractional/missing values rejected",
            "missing_values": "explicit NA/null only; no zero-fill or imputation",
            "annotation_id_policy": "exact match; version suffixes flagged, never stripped",
            "psi_definition": "sum(inclusion_junctions) / (sum(inclusion) + sum(skipping))",
            "psi_zero_denominator": "explicit null with SPLICING_ZERO_DENOMINATOR warning",
            "event_types": ["cassette_exon"],
        },
    }


def psi_rows(report: dict) -> list[list[str]]:
    """Flatten event PSI into deterministic TSV rows (without header)."""
    rows: list[list[str]] = []
    samples = report.get("samples", {}).get("sample_ids", [])
    conds = report.get("samples", {}).get("condition_by_sample", {})
    for eid in sorted(report.get("events", {})):
        ev = report["events"][eid]
        for sid in samples:
            psi = ev["psi"].get(sid)
            inc = ev["inclusion_reads"].get(sid)
            skip = ev["skipping_reads"].get(sid)
            rows.append([
                eid, ev["gene_id"], ev["target_exon_id"], sid,
                conds.get(sid, ""),
                "" if inc is None else (str(int(inc)) if float(inc).is_integer() else str(inc)),
                "" if skip is None else (str(int(skip)) if float(skip).is_integer() else str(skip)),
                "NA" if psi is None else f"{psi:.6f}",
            ])
    return rows


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Validate a splicing feasibility fixture/input directory "
                    "(issue #25 scoping artifact; not a splicing pipeline)."
    )
    parser.add_argument("--input-dir", default=str(
        Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "splicing"
    ), help="Directory with samples.tsv, annotation_exons.tsv, junctions.tsv, "
            "events.tsv and count matrices (default: repository fixture).")
    parser.add_argument("--report", help="Optional path to write the JSON report.")
    parser.add_argument("--psi-tsv", help="Optional path to write per-sample PSI TSV.")
    parser.add_argument("--list-diagnostics", action="store_true",
                        help="Print the diagnostic catalog as JSON and exit.")
    args = parser.parse_args(argv)

    if args.list_diagnostics:
        print(json.dumps(DIAGNOSTIC_CATALOG, indent=2, ensure_ascii=False))
        return 0

    report = validate_splicing_fixture(args.input_dir)
    text = json.dumps(report, indent=2, ensure_ascii=False)
    if args.report:
        out = Path(args.report)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text + "\n", encoding="utf-8", newline="\n")
    if args.psi_tsv:
        out = Path(args.psi_tsv)
        out.parent.mkdir(parents=True, exist_ok=True)
        header = ["event_id", "gene_id", "target_exon_id", "sample_id",
                  "condition", "inclusion_reads", "skipping_reads", "psi"]
        lines = ["\t".join(header)]
        lines.extend("\t".join(r) for r in psi_rows(report))
        out.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(text)
    return 1 if report["status"] == "error" else 0


if __name__ == "__main__":
    sys.exit(main())
