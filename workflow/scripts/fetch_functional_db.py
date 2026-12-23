#!/usr/bin/env python3
"""Download and cache public functional-annotation databases for RTrans.

Uses the chunked/resumable downloader in ``rtrans_core.download`` (default
64 KiB chunks) and records URL/size/SHA-256/ETag provenance in
``functional_resources.manifest.json``.  Partial failures are explicit
statuses and do not erase successfully downloaded resources.
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

from rtrans_core.download import (
    DEFAULT_CHUNK_SIZE,
    DEFAULT_RETRIES,
    download_file_chunked,
)
from rtrans_core.io import atomic_write_json

RESOURCES = (
    {
        "id": "planttfdb_ath_tf_list",
        "group": "planttfdb",
        "rel": "planttfdb/Ath_TF_list.txt.gz",
        "url": "https://planttfdb.gao-lab.org/download/TF_list/Ath_TF_list.txt.gz",
        "note": "PlantTFDB 5.0 Arabidopsis thaliana TF list (TF_ID, Gene_ID, Family)",
    },
    {
        "id": "planttfdb_mtr_tf_list",
        "group": "planttfdb",
        "rel": "planttfdb/Mtr_TF_list.txt.gz",
        "url": "https://planttfdb.gao-lab.org/download/TF_list/Mtr_TF_list.txt.gz",
        "note": "PlantTFDB 5.0 Medicago truncatula TF list (TF_ID, Gene_ID, Family)",
    },
    {
        "id": "planttfdb_lus_tf_list",
        "group": "planttfdb",
        "rel": "planttfdb/Lus_TF_list.txt.gz",
        "url": "https://planttfdb.gao-lab.org/download/TF_list/Lus_TF_list.txt.gz",
        "note": "PlantTFDB 5.0 Linum usitatissimum TF list",
    },
    {
        "id": "planttfdb_ahy_tf_list",
        "group": "planttfdb",
        "rel": "planttfdb/Ahy_TF_list.txt.gz",
        "url": "https://planttfdb.gao-lab.org/download/TF_list/Ahy_TF_list.txt.gz",
        "note": "PlantTFDB 5.0 Amaranthus hypochondriacus TF list",
    },
    {
        "id": "cazy_data",
        "group": "cazy",
        "rel": "cazy/cazy_data.zip",
        "url": "https://www.cazy.org/IMG/cazy_data/cazy_data.zip",
        "note": "CAZy database data archive",
    },
    {
        "id": "mapman_x9_basic_diagrams",
        "group": "mapman",
        "rel": "mapman/X9.0_all_basic_diagrams.tar",
        "url": "https://www.plabipd.de/img/mapman_Xall/X9.0_all_basic_diagrams.tar",
        "note": "MapMan X9.0 basic diagrams archive",
    },
    {
        "id": "mapman_x9_lignin",
        "group": "mapman",
        "rel": "mapman/X9.0_Lignin.zip",
        "url": "https://www.plabipd.de/img/mapman_Xall/X9.0_Lignin.zip",
        "note": "MapMan X9.0 monolignol/lignin diagram",
    },
    {
        "id": "plantregmap_merged_ath",
        "group": "plantregmap",
        "rel": "plantregmap/regulation_merged_Ath.txt",
        "url": "ftp://ftp.cbi.pku.edu.cn/pub/database/PlantRegMap/08-download/Arabidopsis_thaliana/binding/regulation_merged_Ath.txt",
        "note": "PlantRegMap Arabidopsis merged TF-target regulations (FunTFBS/ChIP-seq/literature/motif evidence)",
    },
    {
        "id": "plantregmap_funtfbs_ath",
        "group": "plantregmap",
        "rel": "plantregmap/regulation_from_FunTFBS_Ath.txt",
        "url": "ftp://ftp.cbi.pku.edu.cn/pub/database/PlantRegMap/08-download/Arabidopsis_thaliana/binding/regulation_from_FunTFBS_Ath.txt",
        "note": "PlantRegMap Arabidopsis FunTFBS TF-target regulations",
    },
    {
        "id": "plantregmap_merged_mtr",
        "group": "plantregmap",
        "rel": "plantregmap/regulation_merged_Mtr.txt",
        "url": "ftp://ftp.cbi.pku.edu.cn/pub/database/PlantRegMap/08-download/Medicago_truncatula/binding/regulation_merged_Mtr.txt",
        "note": "PlantRegMap Medicago truncatula merged TF-target regulations",
    },
    {
        "id": "plantregmap_funtfbs_mtr",
        "group": "plantregmap",
        "rel": "plantregmap/regulation_from_FunTFBS_Mtr.txt",
        "url": "ftp://ftp.cbi.pku.edu.cn/pub/database/PlantRegMap/08-download/Medicago_truncatula/binding/regulation_from_FunTFBS_Mtr.txt",
        "note": "PlantRegMap Medicago truncatula FunTFBS TF-target regulations",
    },
)


def fetch_functional_db(root, out_dir=None, *, chunk_size=DEFAULT_CHUNK_SIZE,
                        retries=DEFAULT_RETRIES, refresh=False, only=None,
                        timeout=120, workers=1):
    root = Path(root).resolve()
    out = Path(out_dir) if out_dir else root / "resources" / "functional_db"
    if not out.is_absolute():
        out = root / out
    out.mkdir(parents=True, exist_ok=True)
    selected = set(only) if only else None
    resources = []
    files = []
    warnings = []
    for spec in RESOURCES:
        if selected is not None and spec["id"] not in selected and spec["group"] not in selected:
            continue
        dest = out / spec["rel"]
        entry = dict(spec)
        try:
            meta = download_file_chunked(
                spec["url"], dest, chunk_size=chunk_size, retries=retries,
                refresh=refresh, timeout=timeout, workers=workers,
            )
            entry.update({
                "status": "ok",
                "path": spec["rel"],
                "size": meta["size"],
                "sha256": meta["sha256"],
                "mode": meta["mode"],
                "chunks": meta["chunks"],
                "chunk_size": meta["chunk_size"],
                "etag": meta.get("etag"),
                "last_modified": meta.get("last_modified"),
            })
            files.append(spec["rel"])
        except Exception as exc:
            entry.update({"status": "error", "error": str(exc)})
            warnings.append({
                "code": "resource_download_failed",
                "severity": "warning",
                "message": f"{spec['id']}: {exc}",
                "details": {"url": spec["url"]},
            })
        resources.append(entry)
    file_sizes = {}
    for rel in files:
        p = out / rel
        if p.is_file():
            file_sizes[rel] = p.stat().st_size
    manifest = {
        "schema_version": 1,
        "step": "functional_resources",
        "status": "ok" if not warnings else "ok (with warnings)",
        "created": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "chunk_size": int(chunk_size),
        "retries": int(retries),
        "workers": int(workers),
        "out_dir": str(out),
        "resources": resources,
        "files": sorted(files),
        "file_sizes": file_sizes,
        "warnings": warnings,
        "notes": [
            "PlantRegMap TF-target tables are hosted on the public CBI FTP mirror; cached copies are projected to organism genes via shared OrthoFinder orthogroups in regulator_activity when configured.",
            "CAZy data archive lists protein-accession to family assignments; gene-level CAZy classification still requires sequences/HMMs or rule-based annotation descriptions.",
            "MapMan archives are diagram/ontology resources; gene-level MapMan bins require Mercator or an external mapping table.",
        ],
    }
    atomic_write_json(out / "functional_resources.manifest.json", manifest)
    return manifest, out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", default=".", help="RTrans project root")
    ap.add_argument("--out-dir", default=None, help="cache directory (default: resources/functional_db)")
    ap.add_argument("--chunk-size", type=int, default=DEFAULT_CHUNK_SIZE)
    ap.add_argument("--retries", type=int, default=DEFAULT_RETRIES)
    ap.add_argument("--timeout", type=float, default=120.0)
    ap.add_argument("--workers", type=int, default=1,
                    help="parallel Range workers (default 1; use e.g. 16 with --chunk-size 16384 for slow servers)")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--only", action="append", default=[], help="resource id or group (repeatable)")
    args = ap.parse_args(argv)
    manifest, out = fetch_functional_db(
        args.root, args.out_dir, chunk_size=args.chunk_size,
        retries=args.retries, refresh=args.refresh, only=args.only or None,
        timeout=args.timeout, workers=args.workers,
    )
    print(json.dumps({
        "status": manifest["status"],
        "out_dir": str(out),
        "n_resources": len(manifest["resources"]),
        "n_ok": sum(1 for r in manifest["resources"] if r.get("status") == "ok"),
        "n_error": sum(1 for r in manifest["resources"] if r.get("status") != "ok"),
        "warnings": manifest["warnings"],
    }, ensure_ascii=False, indent=2))
    return 0 if manifest["status"].startswith("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
