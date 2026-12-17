#!/usr/bin/env python3
"""Download the current WikiPathways GMT file for the configured species.

Replaces the static 2019-09-10 GMT files bundled with legacy RTrans.
Writes the GMT and a small JSON metadata file (source URL, release date, md5).
For organisms without a current WikiPathways GMT species file, writes an empty
GMT and metadata with status "not_available" (the annotation resource builder
records the collection as skipped instead of failing the pipeline).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

LISTING_URL = "https://data.wikipathways.org/current/gmt/"

# Normalised species names/codes -> WikiPathways file species suffix.
SPECIES_FILES = {
    "hsa": "Homo_sapiens", "human": "Homo_sapiens", "homosapiens": "Homo_sapiens",
    "mmu": "Mus_musculus", "mouse": "Mus_musculus", "musmusculus": "Mus_musculus",
    "rno": "Rattus_norvegicus", "rat": "Rattus_norvegicus", "rattusnorvegicus": "Rattus_norvegicus",
    "dme": "Drosophila_melanogaster", "fly": "Drosophila_melanogaster",
    "drosophilamelanogaster": "Drosophila_melanogaster",
    "ptr": "Pan_troglodytes", "chimp": "Pan_troglodytes", "pantroglodytes": "Pan_troglodytes",
    "dre": "Danio_rerio", "zebrafish": "Danio_rerio", "daniorerio": "Danio_rerio",
    "cel": "Caenorhabditis_elegans", "worm": "Caenorhabditis_elegans",
    "caenorhabditiselegans": "Caenorhabditis_elegans",
    "sce": "Saccharomyces_cerevisiae", "yeast": "Saccharomyces_cerevisiae",
    "saccharomycescerevisiae": "Saccharomyces_cerevisiae",
    "ath": "Arabidopsis_thaliana", "arabidopsis": "Arabidopsis_thaliana",
    "arabidopsisthaliana": "Arabidopsis_thaliana",
    "osa": "Oryza_sativa", "rice": "Oryza_sativa", "oryzasativa": "Oryza_sativa",
    "zma": "Zea_mays", "maize": "Zea_mays", "zeamays": "Zea_mays",
    "ptr_poplar": "Populus_trichocarpa", "poplar": "Populus_trichocarpa",
    "populustrichocarpa": "Populus_trichocarpa",
    "sly": "Solanum_lycopersicum", "tomato": "Solanum_lycopersicum",
    "solanumlycopersicum": "Solanum_lycopersicum",
    "bta": "Bos_taurus", "bostaurus": "Bos_taurus",
    "cfa": "Canis_familiaris", "canisfamiliaris": "Canis_familiaris",
    "eca": "Equus_caballus", "equuscaballus": "Equus_caballus",
    "gga": "Gallus_gallus", "gallusgallus": "Gallus_gallus",
    "ssc": "Sus_scrofa", "susscrofa": "Sus_scrofa",
    "aga": "Anopheles_gambiae", "anophelesgambiae": "Anopheles_gambiae",
}


def normalise_species(value: str) -> str:
    s = str(value).strip().lower()
    s = re.sub(r"[\s_\-\.]+", "", s)
    return s


def fetch(url: str, timeout: int = 90) -> bytes:
    """Fetch URL with the system curl client.

    Python's urllib may pick a blackholed IPv6 route on some compute servers,
    whereas curl over IPv4 is fast and reliable here.
    """
    cmd = [
        "curl", "-fsSL", "--max-time", str(timeout), "--retry", "3", "--retry-delay", "3",
        "-A", "RTrans-snakemake/1.0", url,
    ]
    proc = subprocess.run(cmd, capture_output=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"curl failed with exit code {proc.returncode}: "
            f"{proc.stderr.decode('utf-8', errors='replace').strip()}"
        )
    return proc.stdout


def write_not_available(args, species: str, file_species, reason: str) -> int:
    args.out_gmt.parent.mkdir(parents=True, exist_ok=True)
    args.out_gmt.write_bytes(b"")
    meta = {
        "species": species,
        "file_species": file_species,
        "status": "not_available",
        "reason": reason,
        "listing_url": LISTING_URL,
        "downloaded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_pathways": 0,
        "size_bytes": 0,
        "md5": hashlib.md5(b"").hexdigest(),
    }
    args.out_meta.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"WikiPathways GMT not available for {species!r} ({reason}); wrote empty GMT -> {args.out_gmt}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--species", required=True)
    ap.add_argument("--out-gmt", required=True, type=Path)
    ap.add_argument("--out-meta", required=True, type=Path)
    args = ap.parse_args()

    species = args.species.strip()
    file_species = SPECIES_FILES.get(normalise_species(species))
    if not file_species:
        return write_not_available(args, species, None,
                                   "species is not present in WikiPathways current GMT listing")

    listing = fetch(LISTING_URL).decode("utf-8", errors="replace")
    pattern = re.compile(
        r'href="(wikipathways-(\d{8})-gmt-' + re.escape(file_species) + r'\.gmt)"'
    )
    matches = sorted(set(pattern.findall(listing)), key=lambda m: m[1], reverse=True)
    if not matches:
        fallback = re.findall(
            r'href="([^"]*gmt-' + re.escape(file_species) + r'\.gmt)"', listing
        )
        if not fallback:
            return write_not_available(args, species, file_species,
                                       f"no current GMT file for {file_species} in listing")
        filename = fallback[0].split("/")[-1]
        date_match = re.search(r"(\d{8})", filename)
        release_date = date_match.group(1) if date_match else ""
    else:
        filename, release_date = matches[0]

    url = LISTING_URL.rstrip("/") + "/" + filename
    print(f"Downloading current WikiPathways GMT: {url}")
    data = fetch(url)
    lines = [ln for ln in data.decode("utf-8", errors="replace").splitlines() if ln.strip()]
    if not lines or "\t" not in lines[0]:
        print("error: downloaded GMT file looks invalid", file=sys.stderr)
        return 1

    args.out_gmt.parent.mkdir(parents=True, exist_ok=True)
    args.out_gmt.write_bytes(data)
    meta = {
        "species": species,
        "file_species": file_species,
        "status": "ok",
        "filename": filename,
        "release_date": release_date,
        "source_url": url,
        "listing_url": LISTING_URL,
        "downloaded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_pathways": len(lines),
        "size_bytes": len(data),
        "md5": hashlib.md5(data).hexdigest(),
    }
    args.out_meta.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"Saved {len(lines)} pathways ({release_date}, {len(data)} bytes) -> {args.out_gmt}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
