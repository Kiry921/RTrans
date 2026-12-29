#!/usr/bin/env python3
"""Shared reference gene-family database (OrthoFinder) builder and helpers.

The shared database is a versioned, offline resource consumed by the
``gene_families`` step:

  * organisms registered in ``species_registry.tsv`` get direct family lookup;
  * organisms outside the registry can be projected onto the database with
    DIAMOND (see ``gene_families.py``) and optionally clustered de novo.

Canonical layout::

    <release>/
      manifest.json
      species_registry.tsv
      families.tsv
      members.tsv
      protein_family.tsv
      reference_proteins.faa
      primary_proteomes/<profile_key>.faa
      primary_proteomes/<profile_key>.protein_map.tsv

Only the Python standard library is required.  OrthoFinder/DIAMOND/MCL are
external executables used by the builder and by the runtime DIAMOND provider.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

GENE_FAMILY_DB_SCHEMA_VERSION = 1
TOOL_VERSION = "rtrans-gene-family-db/1"

SPECIES_COLUMNS = [
    "profile_key",
    "code",
    "name",
    "taxid",
    "assembly",
    "annotation_release",
    "fasta_path",
    "gene_id_regex",
    "strip_version",
    "orthofinder_column",
]

REGISTRY_COLUMNS = [
    "profile_key",
    "code",
    "name",
    "taxid",
    "assembly",
    "annotation_release",
    "proteome_sha256",
    "n_genes",
    "n_raw_proteins",
    "primary_fasta",
    "primary_fasta_sha256",
    "gene_id_regex",
    "strip_version",
    "orthofinder_column",
]

FAMILY_COLUMNS = [
    "family_id",
    "family_name",
    "family_source",
    "family_source_version",
    "n_species",
    "n_genes",
]

MEMBER_COLUMNS = [
    "family_id",
    "profile_key",
    "code",
    "gene_id",
    "protein_id",
]

PROTEIN_FAMILY_COLUMNS = [
    "reference_id",
    "family_id",
    "profile_key",
    "code",
    "gene_id",
    "protein_id",
]

DEFAULT_SOURCE_NAME = "shared_orthofinder_db"


def _now_iso(moment=None):
    if moment is None:
        moment = datetime.now(timezone.utc)
    elif isinstance(moment, str):
        return moment
    return moment.astimezone(timezone.utc).isoformat()


def _clean(value):
    if value is None:
        return ""
    return str(value).strip()


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _atomic_write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2, sort_keys=False)
        fh.write("\n")
    os.replace(tmp, path)


def _write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow(["" if row.get(c) is None else row.get(c) for c in columns])
    os.replace(tmp, path)


def _read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader), list(reader.fieldnames or [])


def _resolve_path(root, value):
    p = Path(str(value))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _open_text(path):
    path = Path(path)
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def parse_fasta(path):
    """Yield ``(protein_id, header, sequence)`` records from a FASTA(.gz)."""
    protein_id = None
    header = None
    chunks = []
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if protein_id is not None:
                    yield protein_id, header, "".join(chunks)
                header = line[1:].strip()
                protein_id = header.split()[0] if header else ""
                chunks = []
            elif line:
                chunks.append(line.strip())
    if protein_id is not None:
        yield protein_id, header, "".join(chunks)


def extract_gene_id(header, gene_id_regex=None, strip_version=False):
    """Derive a stable gene identifier from a FASTA header.

    Supported rules:
      * explicit ``gene_id_regex`` (first capture group, or full match when
        the pattern has no capture group);
      * Ensembl ``gene:...`` tag in the description;
      * otherwise the first header token with an isoform suffix such as
        ``.t1``, ``.p1`` or ``.1`` stripped.
    """
    h = str(header or "").strip().lstrip(">")
    if not h:
        return ""
    if gene_id_regex:
        m = re.search(str(gene_id_regex), h)
        if m:
            return m.group(1) if m.groups() else m.group(0)
    m = re.search(r"(?:^|\s)gene:([^\s]+)", h)
    if m:
        gid = m.group(1)
    else:
        gid = h.split()[0]
        if not gene_id_regex:
            gid = re.sub(r"\.(?:[tp]?\d+)$", "", gid)
    if strip_version:
        gid = re.sub(r"\.\d+$", "", gid)
    return gid.strip()


def collapse_proteome(fasta_path, gene_id_regex=None, strip_version=False, min_length=1):
    """Keep the longest protein isoform per gene.

    Returns ``(records, raw_count, skipped_count)`` where ``records`` maps
    ``gene_id -> {"protein_id", "sequence", "n_isoforms"}``.
    """
    best = {}
    raw_count = 0
    skipped = 0
    for protein_id, header, sequence in parse_fasta(fasta_path):
        raw_count += 1
        seq = sequence.replace("*", "").strip()
        if not seq or len(seq) < int(min_length):
            skipped += 1
            continue
        gid = extract_gene_id(header, gene_id_regex, strip_version)
        if not gid:
            skipped += 1
            continue
        prev = best.get(gid)
        if prev is None:
            best[gid] = {"protein_id": protein_id, "sequence": seq, "n_isoforms": 1}
        else:
            prev["n_isoforms"] += 1
            if len(seq) > len(prev["sequence"]):
                prev["protein_id"] = protein_id
                prev["sequence"] = seq
    return best, raw_count, skipped


def write_fasta(path, records):
    """Write ``[(header, sequence), ...]`` to FASTA."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    os.replace(tmp, path)


def _executable_path(name, explicit=None):
    candidate = _clean(explicit) or _clean(name) or "diamond"
    if os.path.isabs(candidate) or os.sep in candidate or (os.altsep and os.altsep in candidate):
        return candidate if Path(candidate).is_file() else None
    return shutil.which(candidate)


def _tool_version(executable, flag="--version"):
    if not executable:
        return None
    ansi = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
    for args in ([executable, flag], [executable, "-v"], [executable, "--version"]):
        try:
            res = subprocess.run(args, capture_output=True, text=True, timeout=30)
        except Exception:
            continue
        text = (res.stdout or res.stderr or "").strip()
        if text:
            first = text.splitlines()[0].strip()
            return ansi.sub("", first).strip()
    return None


def _read_species_table(path):
    rows, _ = _read_tsv(path)
    species = []
    errors = []
    seen_keys = set()
    seen_codes = set()
    for idx, row in enumerate(rows, start=2):
        profile_key = _clean(row.get("profile_key")).lower()
        code = _clean(row.get("code")).lower()
        fasta = _clean(row.get("fasta_path"))
        if not profile_key:
            errors.append(f"species row {idx}: profile_key is required")
            continue
        if profile_key in seen_keys:
            errors.append(f"species row {idx}: duplicate profile_key {profile_key!r}")
        if code and code in seen_codes:
            errors.append(f"species row {idx}: duplicate code {code!r}")
        if not fasta:
            errors.append(f"species row {idx}: fasta_path is required")
        seen_keys.add(profile_key)
        if code:
            seen_codes.add(code)
        species.append(
            {
                "profile_key": profile_key,
                "code": code,
                "name": _clean(row.get("name")) or profile_key,
                "taxid": _clean(row.get("taxid")),
                "assembly": _clean(row.get("assembly")),
                "annotation_release": _clean(row.get("annotation_release")),
                "fasta_path": fasta,
                "gene_id_regex": _clean(row.get("gene_id_regex")) or None,
                "strip_version": str(row.get("strip_version", "")).strip().casefold()
                in ("1", "true", "yes"),
                "orthofinder_column": _clean(row.get("orthofinder_column")) or profile_key,
            }
        )
    if not species:
        errors.append("species table contains no rows")
    return species, errors


def _parse_orthogroups(tsv_path, species):
    """Parse OrthoFinder Orthogroups.tsv into (members, stats, warnings)."""
    by_col = {s["orthofinder_column"].casefold(): s for s in species}
    by_key = {s["profile_key"].casefold(): s for s in species}
    by_code = {s["code"].casefold(): s for s in species if s.get("code")}
    gene_sets = {}
    for s in species:
        gene_sets[s["profile_key"]] = set(s.get("_genes") or [])
    members = []
    warnings = []
    unmapped = 0
    duplicate_gene_rows = 0
    seen_gene_family = set()
    with open(tsv_path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            return [], {"n_rows": 0, "n_unmapped": 0, "duplicate_gene_family": 0}, ["empty Orthogroups.tsv"]
        columns = []
        for idx, col in enumerate(header[1:], start=1):
            key = col.strip().casefold()
            sp = by_col.get(key) or by_key.get(key) or by_code.get(key)
            if sp is None:
                warnings.append(
                    f"OrthoFinder column {col!r} has no matching species in species table; skipped"
                )
                columns.append((idx, None))
            else:
                columns.append((idx, sp))
        n_rows = 0
        for row in reader:
            if not row or not _clean(row[0]):
                continue
            family_id = _clean(row[0])
            n_rows += 1
            for idx, sp in columns:
                if sp is None or idx >= len(row):
                    continue
                cell = _clean(row[idx])
                if not cell:
                    continue
                for raw_gene in re.split(r"[,;]+", cell):
                    raw_gene = _clean(raw_gene)
                    # OrthoFinder Orthogroups cells must use the same gene-ID
                    # normalization as the collapsed proteome. Otherwise a
                    # common .1/.t1 suffix mismatch silently produces an empty
                    # membership table.
                    sp_genes = gene_sets[sp["profile_key"]]
                    gene = extract_gene_id(
                        raw_gene,
                        sp.get("gene_id_regex"),
                        bool(sp.get("strip_version")),
                    )
                    if not gene or gene not in sp_genes:
                        # Explicit FASTA-header regexes (e.g. Ensembl
                        # `gene:...` tags) may not match bare protein IDs in
                        # Orthogroups cells; try the canonical stripped ID,
                        # the collapsed protein-ID map and the raw cell before
                        # reporting the gene as unmapped.
                        fallback_candidates = [
                            extract_gene_id(raw_gene, None, bool(sp.get("strip_version"))),
                            extract_gene_id(raw_gene, None, True),
                            (sp.get("_protein_to_gene") or {}).get(raw_gene, ""),
                            _clean(raw_gene),
                        ]
                        gene = gene or _clean(raw_gene)
                        for alt in fallback_candidates:
                            if alt and alt in sp_genes:
                                gene = alt
                                break
                    if not gene:
                        continue
                    key = (sp["profile_key"], gene)
                    if gene not in sp_genes:
                        unmapped += 1
                        continue
                    if (family_id, sp["profile_key"], gene) in seen_gene_family:
                        continue
                    seen_gene_family.add((family_id, sp["profile_key"], gene))
                    protein_id = (sp.get("_protein_ids") or {}).get(gene, "")
                    members.append(
                        {
                            "family_id": family_id,
                            "profile_key": sp["profile_key"],
                            "code": sp["code"],
                            "gene_id": gene,
                            "protein_id": protein_id,
                        }
                    )
    # Count genes assigned to more than one family (should not happen with
    # OrthoFinder orthogroups, but keep the check explicit).
    seen_gene = {}
    for m in members:
        key = (m["profile_key"], m["gene_id"])
        seen_gene[key] = seen_gene.get(key, 0) + 1
    duplicate_gene_rows = sum(1 for v in seen_gene.values() if v > 1)
    stats = {
        "n_rows": n_rows,
        "n_members": len(members),
        "n_unmapped": unmapped,
        "n_genes_multi_family": duplicate_gene_rows,
    }
    return members, stats, warnings


def _find_orthogroups_tsv(root):
    root = Path(root)
    names = ("orthogroups.tsv", "mcl_orthogroups.tsv")
    if root.is_file() and root.name.casefold() in names:
        return root
    for fname in ("Orthogroups.tsv", "MCL_Orthogroups.tsv"):
        direct = root / "Orthogroups" / fname
        if direct.is_file():
            return direct
    for fname in ("Orthogroups.tsv", "MCL_Orthogroups.tsv"):
        candidates = sorted(root.rglob(fname))
        if candidates:
            return candidates[0]
    return None


def run_orthofinder(proteomes_dir, work_dir, threads=4, diamond_mode="fast", inflation=1.5,
                    executable="orthofinder"):
    exe = _executable_path(executable)
    if not exe:
        raise RuntimeError(f"orthofinder executable not found: {executable}")
    work_dir = Path(work_dir)
    # OrthoFinder refuses to run when a non-default -o directory already
    # exists, so remove an empty leftover and keep the log outside it.
    if work_dir.exists():
        if any(work_dir.iterdir()):
            raise RuntimeError(
                f"OrthoFinder output directory already exists and is not empty: {work_dir}"
            )
        work_dir.rmdir()
    cmd = [
        exe,
        "-f", str(proteomes_dir),
        "-S", "diamond",
        "-og",
        "-t", str(max(1, int(threads))),
        "-a", str(max(1, int(threads))),
        "-I", str(float(inflation)),
        "-o", str(work_dir),
    ]
    if diamond_mode:
        # OrthoFinder's -S diamond uses DIAMOND; extra DIAMOND mode is
        # controlled by OrthoFinder itself, so record the requested mode.
        pass
    log_path = work_dir.parent / (work_dir.name + ".orthofinder.log")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8", newline="\n") as log:
        log.write("$ " + " ".join(cmd) + "\n")
        log.flush()
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0:
        tail = ""
        try:
            tail = "\n".join(log_path.read_text(encoding="utf-8", errors="replace").splitlines()[-20:])
        except Exception:
            pass
        raise RuntimeError(f"orthofinder failed (exit {proc.returncode}): {tail}")
    tsv = _find_orthogroups_tsv(work_dir)
    if tsv is None:
        raise RuntimeError(f"OrthoFinder finished but Orthogroups.tsv was not found under {work_dir}")
    return tsv, cmd, _tool_version(exe, "-v")


def build_shared_family_db(
    species,
    out_dir,
    release,
    orthogroups_tsv=None,
    run_orthofinder_flag=False,
    threads=4,
    diamond_mode="fast",
    inflation=1.5,
    orthofinder_executable="orthofinder",
    min_protein_length=1,
    source_name=DEFAULT_SOURCE_NAME,
    created=None,
    extra_manifest=None,
):
    """Build a shared gene-family database from species proteomes + OrthoFinder."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    primary_dir = out_path / "primary_proteomes"
    primary_dir.mkdir(parents=True, exist_ok=True)
    protein_map_dir = out_path / "protein_maps"
    protein_map_dir.mkdir(parents=True, exist_ok=True)
    release_s = _clean(release)
    if not release_s:
        raise ValueError("release is required")
    species = [dict(s) for s in species]
    if not species:
        raise ValueError("at least one species is required")
    warnings = []
    registry_rows = []
    fasta_records = []
    protein_rows = []

    for sp in species:
        fasta_path = Path(sp["fasta_path"])
        if not fasta_path.is_file():
            raise FileNotFoundError(f"proteome FASTA not found for {sp['profile_key']}: {fasta_path}")
        raw_sha = _sha256_file(fasta_path)
        collapsed, raw_count, skipped = collapse_proteome(
            fasta_path,
            sp.get("gene_id_regex"),
            bool(sp.get("strip_version")),
            min_protein_length,
        )
        if not collapsed:
            raise ValueError(f"no usable protein sequences in {fasta_path}")
        sp["_genes"] = set(collapsed)
        sp["_protein_ids"] = {g: rec["protein_id"] for g, rec in collapsed.items()}
        sp["_protein_to_gene"] = {rec["protein_id"]: g for g, rec in collapsed.items()}
        primary_fasta = primary_dir / f"{sp['profile_key']}.faa"
        write_fasta(primary_fasta, [(g, collapsed[g]["sequence"]) for g in sorted(collapsed)])
        map_rows = []
        for g in sorted(collapsed):
            rec = collapsed[g]
            map_rows.append(
                {
                    "gene_id": g,
                    "protein_id": rec["protein_id"],
                    "n_isoforms": rec["n_isoforms"],
                    "length": len(rec["sequence"]),
                }
            )
            reference_id = f"{sp['profile_key']}|{g}"
            fasta_records.append((reference_id, rec["sequence"]))
            protein_rows.append(
                {
                    "reference_id": reference_id,
                    "profile_key": sp["profile_key"],
                    "code": sp["code"],
                    "gene_id": g,
                    "protein_id": rec["protein_id"],
                }
            )
        _write_tsv(
            protein_map_dir / f"{sp['profile_key']}.protein_map.tsv",
            ["gene_id", "protein_id", "n_isoforms", "length"],
            map_rows,
        )
        registry_rows.append(
            {
                "profile_key": sp["profile_key"],
                "code": sp["code"],
                "name": sp.get("name") or sp["profile_key"],
                "taxid": sp.get("taxid") or "",
                "assembly": sp.get("assembly") or "",
                "annotation_release": sp.get("annotation_release") or "",
                "proteome_sha256": raw_sha,
                "n_genes": len(collapsed),
                "n_raw_proteins": raw_count,
                "primary_fasta": f"primary_proteomes/{sp['profile_key']}.faa",
                "primary_fasta_sha256": _sha256_file(primary_fasta),
                "gene_id_regex": sp.get("gene_id_regex") or "",
                "strip_version": "true" if sp.get("strip_version") else "false",
                "orthofinder_column": sp.get("orthofinder_column") or sp["profile_key"],
            }
        )
        if skipped:
            warnings.append(
                f"{sp['profile_key']}: skipped {skipped} protein(s) shorter than {min_protein_length} aa or empty"
            )

    orthofinder_info = {}
    if orthogroups_tsv is None:
        if not run_orthofinder_flag:
            raise ValueError("provide orthogroups_tsv or set run_orthofinder_flag=True")
        work_dir = out_path / "orthofinder"
        tsv, cmd, version = run_orthofinder(
            primary_dir,
            work_dir,
            threads=threads,
            diamond_mode=diamond_mode,
            inflation=inflation,
            executable=orthofinder_executable,
        )
        orthofinder_info = {
            "mode": "run",
            "version": version,
            "command": cmd,
            "results_dir": "orthofinder",
            "log_file": "orthofinder.orthofinder.log",
        }
    else:
        tsv = Path(orthogroups_tsv)
        if not tsv.is_file():
            raise FileNotFoundError(f"Orthogroups.tsv not found: {tsv}")
        orthofinder_info = {
            "mode": "import",
            "version": _clean(extra_manifest.get("orthofinder_version") if extra_manifest else "") or None,
            "results_dir": None,
        }
    members, stats, parse_warnings = _parse_orthogroups(tsv, species)
    warnings.extend(parse_warnings)
    if stats["n_unmapped"]:
        warnings.append(
            f"{stats['n_unmapped']} Orthogroups gene reference(s) did not match "
            "collapsed proteomes and were skipped"
        )
    if not members:
        raise ValueError(
            "Orthogroups produced no usable memberships "
            f"({stats['n_unmapped']} unmapped gene reference(s) across {stats['n_rows']} rows); "
            "check gene ID normalization and OrthoFinder column names"
        )

    # Attach family_id to protein_family rows and reference fasta.
    fam_by_ref = {}
    for m in members:
        ref = f"{m['profile_key']}|{m['gene_id']}"
        fam_by_ref[ref] = m["family_id"]
    protein_family_rows = []
    for row in protein_rows:
        fam = fam_by_ref.get(row["reference_id"])
        if fam:
            row = dict(row)
            row["family_id"] = fam
            protein_family_rows.append(row)
    # Sort deterministically.
    members.sort(key=lambda r: (r["family_id"], r["profile_key"], r["gene_id"]))
    protein_family_rows.sort(key=lambda r: (r["family_id"], r["profile_key"], r["gene_id"]))
    ref_fasta_rows = []
    seq_by_ref = dict(fasta_records)
    for row in protein_family_rows:
        ref = row["reference_id"]
        if ref in seq_by_ref:
            ref_fasta_rows.append((ref, seq_by_ref[ref]))

    family_members = {}
    family_species = {}
    for m in members:
        family_members.setdefault(m["family_id"], set()).add((m["profile_key"], m["gene_id"]))
        family_species.setdefault(m["family_id"], set()).add(m["profile_key"])
    family_rows = []
    for fam in sorted(family_members):
        family_rows.append(
            {
                "family_id": fam,
                "family_name": fam,
                "family_source": source_name,
                "family_source_version": release_s,
                "n_species": len(family_species[fam]),
                "n_genes": len(family_members[fam]),
            }
        )

    _write_tsv(out_path / "species_registry.tsv", REGISTRY_COLUMNS, registry_rows)
    _write_tsv(out_path / "families.tsv", FAMILY_COLUMNS, family_rows)
    _write_tsv(out_path / "members.tsv", MEMBER_COLUMNS, members)
    _write_tsv(out_path / "protein_family.tsv", PROTEIN_FAMILY_COLUMNS, protein_family_rows)
    write_fasta(out_path / "reference_proteins.faa", ref_fasta_rows)

    files = [
        "species_registry.tsv",
        "families.tsv",
        "members.tsv",
        "protein_family.tsv",
        "reference_proteins.faa",
    ]
    for sp in species:
        files.append(f"primary_proteomes/{sp['profile_key']}.faa")
        files.append(f"protein_maps/{sp['profile_key']}.protein_map.tsv")
    file_sizes = {}
    file_sha = {}
    for rel in files:
        p = out_path / rel
        file_sizes[rel] = p.stat().st_size
        file_sha[rel] = _sha256_file(p)
    n_unassigned = sum(
        len(s["_genes"]) for s in species
    ) - len({(m["profile_key"], m["gene_id"]) for m in members})
    manifest = {
        "step": "gene_family_db",
        "schema_version": GENE_FAMILY_DB_SCHEMA_VERSION,
        "release": release_s,
        "created": _now_iso(created),
        "source_name": source_name,
        "tool_version": TOOL_VERSION,
        "orthofinder": orthofinder_info,
        "species": [
            {
                "profile_key": s["profile_key"],
                "code": s["code"],
                "name": s.get("name") or s["profile_key"],
                "taxid": s.get("taxid") or "",
                "assembly": s.get("assembly") or "",
                "annotation_release": s.get("annotation_release") or "",
                "orthofinder_column": s.get("orthofinder_column") or s["profile_key"],
            }
            for s in species
        ],
        "n_species": len(species),
        "n_genes": sum(len(s["_genes"]) for s in species),
        "n_families": len(family_rows),
        "n_memberships": len(members),
        "n_reference_proteins": len(ref_fasta_rows),
        "n_unassigned_genes": max(0, n_unassigned),
        "parse_stats": stats,
        "warnings": warnings,
        "files": files,
        "file_sizes": file_sizes,
        "file_sha256": file_sha,
    }
    if extra_manifest:
        for key, value in extra_manifest.items():
            if key not in manifest:
                manifest[key] = value
    _atomic_write_json(out_path / "manifest.json", manifest)
    return manifest


def validate_shared_family_db(db_dir):
    """Validate a shared family DB layout, hashes and cross-references."""
    db_path = Path(db_dir)
    errors = []
    manifest_path = db_path / "manifest.json"
    if not manifest_path.is_file():
        return {"ok": False, "errors": [f"manifest.json not found in {db_path}"], "counts": {}}
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        return {"ok": False, "errors": [f"cannot parse manifest.json: {exc}"], "counts": {}}
    if manifest.get("step") != "gene_family_db":
        errors.append("manifest.step must be 'gene_family_db'")
    if manifest.get("schema_version") != GENE_FAMILY_DB_SCHEMA_VERSION:
        errors.append("unsupported manifest schema_version")
    files = manifest.get("files") or []
    for rel in files:
        p = db_path / rel
        if not p.is_file():
            errors.append(f"missing file: {rel}")
            continue
        sizes = manifest.get("file_sizes") or {}
        if rel in sizes and int(sizes[rel]) != p.stat().st_size:
            errors.append(f"size mismatch: {rel}")
        hashes = manifest.get("file_sha256") or {}
        if rel in hashes and hashes[rel] != _sha256_file(p):
            errors.append(f"sha256 mismatch: {rel}")
    for rel in ("species_registry.tsv", "families.tsv", "members.tsv",
                "protein_family.tsv", "reference_proteins.faa"):
        if rel not in files:
            errors.append(f"required file not declared in manifest: {rel}")
    counts = {}
    try:
        registry, _ = _read_tsv(db_path / "species_registry.tsv")
        families, _ = _read_tsv(db_path / "families.tsv")
        members, _ = _read_tsv(db_path / "members.tsv")
        protein_family, _ = _read_tsv(db_path / "protein_family.tsv")
    except Exception as exc:
        errors.append(f"cannot read normalized tables: {exc}")
        return {"ok": False, "errors": errors, "counts": counts}
    if not members:
        errors.append("members.tsv contains no memberships")
    registry_keys = {_clean(r.get("profile_key")) for r in registry}
    family_ids = {_clean(r.get("family_id")) for r in families}
    member_keys = set()
    for idx, r in enumerate(members, start=2):
        fam = _clean(r.get("family_id"))
        pk = _clean(r.get("profile_key"))
        gene = _clean(r.get("gene_id"))
        if not fam or not pk or not gene:
            errors.append(f"members.tsv row {idx}: missing family_id/profile_key/gene_id")
        if fam and fam not in family_ids:
            errors.append(f"members.tsv row {idx}: unknown family_id {fam!r}")
        if pk and pk not in registry_keys:
            errors.append(f"members.tsv row {idx}: unknown profile_key {pk!r}")
        key = (pk, gene)
        if key in member_keys:
            errors.append(f"members.tsv row {idx}: duplicate membership {key!r}")
        member_keys.add(key)
    protein_family_keys = set()
    for idx, r in enumerate(protein_family, start=2):
        fam = _clean(r.get("family_id"))
        ref = _clean(r.get("reference_id"))
        if fam not in family_ids:
            errors.append(f"protein_family.tsv row {idx}: unknown family_id {fam!r}")
        if not ref:
            errors.append(f"protein_family.tsv row {idx}: missing reference_id")
        if ref in protein_family_keys:
            errors.append(f"protein_family.tsv row {idx}: duplicate reference_id {ref!r}")
        protein_family_keys.add(ref)
    # Check reference FASTA headers match protein_family.tsv.
    fasta_ids = set()
    try:
        for protein_id, _header, _seq in parse_fasta(db_path / "reference_proteins.faa"):
            if protein_id in fasta_ids:
                errors.append(f"duplicate reference FASTA header: {protein_id}")
            fasta_ids.add(protein_id)
    except Exception as exc:
        errors.append(f"cannot read reference_proteins.faa: {exc}")
    missing_refs = sorted(protein_family_keys - fasta_ids)
    if missing_refs:
        errors.append(f"protein_family.tsv has {len(missing_refs)} reference(s) absent from FASTA")
    extra_fasta = sorted(fasta_ids - protein_family_keys)
    if extra_fasta:
        errors.append(f"reference_proteins.faa has {len(extra_fasta)} header(s) absent from protein_family.tsv")
    counts = {
        "n_species": len(registry),
        "n_families": len(families),
        "n_memberships": len(members),
        "n_protein_family_rows": len(protein_family),
        "n_reference_proteins": len(fasta_ids),
    }
    for key, expected_key in (
        ("n_species", "n_species"),
        ("n_families", "n_families"),
        ("n_memberships", "n_memberships"),
        ("n_reference_proteins", "n_reference_proteins"),
    ):
        if expected_key in manifest and int(manifest[expected_key]) != counts[key]:
            errors.append(
                f"manifest.{expected_key}={manifest[expected_key]} differs from table count {counts[key]}"
            )
    return {"ok": not errors, "errors": errors, "counts": counts, "manifest": manifest}


def load_shared_family_db(db_dir, root=None):
    """Load manifest and registry tables for runtime providers."""
    p = Path(str(db_dir))
    if not p.is_absolute() and root is not None:
        p = Path(root) / p
    manifest_path = p / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"shared family database manifest not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    registry, _ = _read_tsv(p / "species_registry.tsv")
    families, _ = _read_tsv(p / "families.tsv")
    return {
        "path": p,
        "manifest": manifest,
        "release": _clean(manifest.get("release")) or "unknown",
        "source_name": _clean(manifest.get("source_name")) or DEFAULT_SOURCE_NAME,
        "registry": registry,
        "families": families,
        "family_by_id": {_clean(r.get("family_id")): r for r in families},
    }


def match_registry(registry, organism, registry_id=None):
    """Find a registry row for an RTrans organism profile (or explicit id)."""
    org = organism or {}
    wanted_id = _clean(registry_id).casefold()
    profile_key = _clean(org.get("profile_key")).casefold()
    code = _clean(org.get("code")).casefold()
    if wanted_id:
        for row in registry:
            keys = {
                _clean(row.get("profile_key")).casefold(),
                _clean(row.get("code")).casefold(),
                _clean(row.get("orthofinder_column")).casefold(),
            }
            if wanted_id in keys:
                return row
        return None
    matches = []
    for row in registry:
        if profile_key and _clean(row.get("profile_key")).casefold() == profile_key:
            matches.append(row)
            continue
        if code and _clean(row.get("code")).casefold() == code:
            matches.append(row)
    if not matches:
        return None
    # Prefer exact profile_key match if both code and key matched.
    for row in matches:
        if profile_key and _clean(row.get("profile_key")).casefold() == profile_key:
            return row
    return matches[0]


def _main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)

    bp = sub.add_parser("build", help="Build a shared family DB from proteomes + OrthoFinder")
    bp.add_argument("--species-table", required=True, help="TSV with profile_key, code, name, fasta_path, ...")
    bp.add_argument("--out-dir", required=True)
    bp.add_argument("--release", required=True)
    bp.add_argument("--orthogroups-tsv", default=None, help="Import existing OrthoFinder Orthogroups.tsv")
    bp.add_argument("--orthofinder-dir", default=None, help="Import existing OrthoFinder results dir")
    bp.add_argument("--run-orthofinder", action="store_true", help="Run OrthoFinder on primary proteomes")
    bp.add_argument("--threads", type=int, default=4)
    bp.add_argument("--diamond-mode", default="fast")
    bp.add_argument("--inflation", type=float, default=1.5)
    bp.add_argument("--orthofinder-executable", default="orthofinder")
    bp.add_argument("--min-protein-length", type=int, default=1)
    bp.add_argument("--source-name", default=DEFAULT_SOURCE_NAME)
    bp.add_argument("--created", default=None)

    vp = sub.add_parser("validate", help="Validate a shared family DB")
    vp.add_argument("--db", required=True)

    ip = sub.add_parser("inspect", help="Show shared family DB summary")
    ip.add_argument("--db", required=True)

    args = ap.parse_args(argv)
    if args.command == "validate":
        res = validate_shared_family_db(args.db)
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res["ok"] else 1
    if args.command == "inspect":
        db = load_shared_family_db(args.db)
        print(json.dumps({
            "path": str(db["path"]),
            "release": db["release"],
            "n_species": len(db["registry"]),
            "n_families": len(db["families"]),
            "species": [r.get("profile_key") for r in db["registry"]],
        }, ensure_ascii=False, indent=2))
        return 0
    species, errors = _read_species_table(args.species_table)
    if errors:
        for err in errors:
            print(f"error: {err}", file=sys.stderr)
        return 2
    for sp in species:
        if not os.path.isabs(sp["fasta_path"]):
            sp["fasta_path"] = str((Path(args.species_table).resolve().parent / sp["fasta_path"]).resolve())
    tsv = args.orthogroups_tsv
    if args.orthofinder_dir:
        found = _find_orthogroups_tsv(args.orthofinder_dir)
        if found is None:
            print(f"error: Orthogroups.tsv not found under {args.orthofinder_dir}", file=sys.stderr)
            return 2
        tsv = str(found)
    if not tsv and not args.run_orthofinder:
        print("error: provide --orthogroups-tsv/--orthofinder-dir or --run-orthofinder", file=sys.stderr)
        return 2
    try:
        manifest = build_shared_family_db(
            species,
            out_dir=args.out_dir,
            release=args.release,
            orthogroups_tsv=tsv,
            run_orthofinder_flag=args.run_orthofinder,
            threads=args.threads,
            diamond_mode=args.diamond_mode,
            inflation=args.inflation,
            orthofinder_executable=args.orthofinder_executable,
            min_protein_length=args.min_protein_length,
            source_name=args.source_name,
            created=args.created,
        )
    except Exception as exc:
        print(f"error: build failed: {exc}", file=sys.stderr)
        return 1
    print(
        f"built shared gene-family DB release={manifest['release']} "
        f"species={manifest['n_species']} families={manifest['n_families']} "
        f"memberships={manifest['n_memberships']} genes={manifest['n_genes']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(_main())
