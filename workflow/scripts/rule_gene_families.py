#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``gene_families``."""

import os

from gene_families import generate_gene_families

params = snakemake.params
manifest, _ = generate_gene_families(
    root=params.root,
    results_dir=params.results_dir,
    out_dir=params.out_dir,
    organism=params.organism,
    config=params.options,
)
log_file = params.log_file
os.makedirs(os.path.dirname(log_file), exist_ok=True)
with open(log_file, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(
        f"step=gene_families status={manifest['status']} "
        f"families={manifest['n_families']} memberships={manifest['n_memberships']} "
        f"genes={manifest['n_genes']} sources={manifest['resolved_sources']}\n"
    )
    for src in manifest.get("sources") or []:
        fh.write(
            f"source={src.get('source')} status={src.get('status')} "
            f"families={src.get('n_families')} memberships={src.get('n_memberships')} "
            f"unmapped={src.get('n_unmapped_members')} detail={src.get('status_detail')}\n"
        )
    for warning in manifest.get("warnings") or []:
        fh.write(f"warning: {warning}\n")
    for rel in manifest.get("files") or []:
        fh.write(f"wrote {rel} ({manifest['file_sizes'].get(rel)} bytes)\n")
