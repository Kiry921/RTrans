#!/usr/bin/env python3
"""Generate and run reproducible RTrans benchmark fixtures (issue #11).

The generator creates a self-contained temporary Snakemake project directory
with synthetic counts, samples, a synthetic cached annotation/gene-set
collection and a generated ``config/config.yaml`` (legacy steps disabled).
It links/copies the actual workflow code from this repository, so the fixture
measures the real rules and scripts without network access or external
annotation downloads.

Profiles (see ``benchmarks/profiles/*.yaml``):
  * ``descriptive`` - two-sample log2FC-only, 2 samples, 2 small models;
  * ``replicated``  - inferential 4v4, 8 samples, 2 models (DESeq2/limma/gene sets);
  * ``many_model``  - 8 samples, 9 balanced models to show scaling with models;
  * ``ci_smoke``    - tiny offline CI smoke fixture (2 samples, features [plots];
                      legacy-disabled custom organism with cached annotation);
  * ``ci_inferential`` - small offline CI inferential fixture (8 samples,
                      2 contrasts, 100 genes, DESeq2/apeglm + limma + fgsea/GSVA).
  * ``representative`` - 24-sample/3-model/2000-gene calibration workload.

Typical server use::

    python benchmarks/run_fixture.py generate --profile replicated \\
        --out-dir /tmp/rtrans_bench/replicated
    python benchmarks/run_fixture.py run --profile replicated \\
        --out-dir /tmp/rtrans_bench/replicated --cores 4
    python workflow/scripts/summarize_benchmarks.py \\
        --benchmarks-dir /tmp/rtrans_bench/replicated/logs/benchmarks \\
        --out-dir /tmp/rtrans_bench/replicated/logs/benchmarks/summary \\
        --config /tmp/rtrans_bench/replicated/config/config.yaml

The runner invokes Snakemake with ``--benchmark-extended`` by default; the
standard benchmark columns are also parsed by ``summarize_benchmarks.py``.
Measurements are NOT committed or fabricated here: record observed values in
``benchmarks/baselines/`` and update the documentation table only after a real
server run.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import math
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

BENCHMARKS_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCHMARKS_DIR.parent
PROFILES_DIR = BENCHMARKS_DIR / "profiles"
RESOURCE_DEFAULTS_FILE = BENCHMARKS_DIR / "resource_defaults.yaml"
ANNOTATION_CODE = "bench"
GENE_SET_COLLECTION = "bench_sets"
SYNTHETIC_ORGANISM_NAME = "RTrans synthetic benchmark organism"

CODE_ITEMS = ("Snakefile", "workflow", "reports")


def load_profile(profile_arg):
    """Load a profile YAML by name (under benchmarks/profiles/) or path."""
    p = Path(profile_arg)
    if not p.exists():
        p = PROFILES_DIR / f"{profile_arg}.yaml"
    if not p.exists():
        known = sorted(x.stem for x in PROFILES_DIR.glob("*.yaml"))
        raise SystemExit(
            f"error: unknown benchmark profile {profile_arg!r}; known profiles: {known}"
        )
    profile = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    if not isinstance(profile, dict):
        raise SystemExit(f"error: profile must be a YAML mapping: {p}")
    validate_profile(profile, source=str(p))
    return profile, p


def validate_profile(profile, source="<profile>"):
    errors = []
    if not isinstance(profile, dict):
        return [f"{source}: profile must be a mapping"]
    name = profile.get("name")
    if not isinstance(name, str) or not name.strip():
        errors.append(f"{source}: `name` must be a non-empty string")
    samples = profile.get("samples")
    models = profile.get("models")
    if not isinstance(samples, list) or len(samples) < 2:
        errors.append(f"{source}: `samples` must contain at least 2 entries")
    if not isinstance(models, list) or not models:
        errors.append(f"{source}: `models` must be a non-empty list")
    else:
        model_names = []
        slugs = set()
        for i, m in enumerate(models):
            if not isinstance(m, dict):
                errors.append(f"{source}: models[{i}] must be a mapping")
                continue
            mname, slug = m.get("name"), m.get("slug")
            if not isinstance(mname, str) or not mname.strip():
                errors.append(f"{source}: models[{i}].name must be non-empty")
            if not isinstance(slug, str) or not slug.strip():
                errors.append(f"{source}: models[{i}].slug must be non-empty")
            elif any(ch not in "abcdefghijklmnopqrstuvwxyz0123456789_" for ch in slug):
                errors.append(f"{source}: models[{i}].slug must match ^[a-z0-9_]+$")
            if slug in slugs:
                errors.append(f"{source}: duplicate slug {slug!r}")
            slugs.add(slug)
            model_names.append(mname)
        if isinstance(samples, list) and model_names:
            sample_names = []
            for i, row in enumerate(samples):
                if not isinstance(row, dict):
                    errors.append(f"{source}: samples[{i}] must be a mapping")
                    continue
                sname = row.get("sample")
                if not isinstance(sname, str) or not sname.strip():
                    errors.append(f"{source}: samples[{i}].sample must be non-empty")
                elif sname in sample_names:
                    errors.append(f"{source}: duplicate sample name {sname!r}")
                sample_names.append(sname)
                for mname in model_names:
                    val = row.get(mname)
                    if val is None or str(val).strip() == "":
                        errors.append(
                            f"{source}: samples[{i}] ({sname}) lacks model column {mname!r}"
                        )
            for mname in model_names:
                vals = {
                    str(row.get(mname)).strip()
                    for row in samples if isinstance(row, dict) and row.get(mname) is not None
                }
                if len(vals) < 2:
                    errors.append(
                        f"{source}: model {mname!r} has fewer than 2 levels in samples"
                    )
    n_genes = profile.get("n_genes")
    if not isinstance(n_genes, int) or isinstance(n_genes, bool) or n_genes < 10:
        errors.append(f"{source}: `n_genes` must be an integer >= 10")
    n_sets = profile.get("n_sets", 1)
    set_size = profile.get("set_size", 5)
    if not isinstance(n_sets, int) or isinstance(n_sets, bool) or n_sets < 1:
        errors.append(f"{source}: `n_sets` must be an integer >= 1")
    if not isinstance(set_size, int) or isinstance(set_size, bool) or set_size < 1:
        errors.append(f"{source}: `set_size` must be an integer >= 1")
    explicit_sets = profile.get("gene_sets")
    if explicit_sets is not None:
        if not isinstance(explicit_sets, list) or not explicit_sets:
            errors.append(f"{source}: `gene_sets` must be a non-empty list when present")
        else:
            seen_ids = set()
            for i, gs in enumerate(explicit_sets):
                if not isinstance(gs, dict):
                    errors.append(f"{source}: gene_sets[{i}] must be a mapping")
                    continue
                term_id = gs.get("term_id")
                if not isinstance(term_id, str) or not term_id.strip():
                    errors.append(f"{source}: gene_sets[{i}].term_id must be a non-empty string")
                elif term_id in seen_ids:
                    errors.append(f"{source}: duplicate gene set term_id {term_id!r}")
                else:
                    seen_ids.add(term_id)
                term_name = gs.get("term_name", term_id)
                if not isinstance(term_name, str) or not term_name.strip():
                    errors.append(f"{source}: gene_sets[{i}].term_name must be a non-empty string")
                start = gs.get("start")
                size = gs.get("size")
                if not isinstance(start, int) or isinstance(start, bool) or start < 0:
                    errors.append(f"{source}: gene_sets[{i}].start must be an integer >= 0")
                if not isinstance(size, int) or isinstance(size, bool) or size < 1:
                    errors.append(f"{source}: gene_sets[{i}].size must be an integer >= 1")
                if (
                    isinstance(start, int) and not isinstance(start, bool)
                    and isinstance(size, int) and not isinstance(size, bool)
                    and isinstance(n_genes, int) and not isinstance(n_genes, bool)
                    and start + size > n_genes
                ):
                    errors.append(
                        f"{source}: gene_sets[{i}] range {start}..{start + size} exceeds "
                        f"n_genes={n_genes}"
                    )
    features = profile.get("features")
    allowed_features = {
        "deseq2", "limma_voom", "limma_trend", "edger_ql",
        "fgsea", "gsva", "ssgsea", "plots",
    }
    if not isinstance(features, list) or not features:
        errors.append(f"{source}: `features` must be a non-empty list")
    else:
        unknown = [f for f in features if f not in allowed_features]
        if unknown:
            errors.append(f"{source}: unknown feature(s) {unknown}")
    if errors:
        raise SystemExit("error: invalid benchmark profile:\n  - " + "\n  - ".join(errors))
    return errors


def load_resource_defaults(path=RESOURCE_DEFAULTS_FILE):
    """Return the documented scheduling-default snapshot from YAML."""
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    defaults = data.get("defaults")
    if not isinstance(defaults, dict):
        raise SystemExit(f"error: invalid resource defaults file: {path}")
    return data, defaults


def resource_config_from_defaults(defaults):
    """Build a config `resources:` mapping from documented rule defaults."""
    resources = {}
    for _rule, spec in defaults.items():
        if not isinstance(spec, dict):
            continue
        for field in ("threads", "mem_mb"):
            info = spec.get(field) or {}
            key = info.get("config_key")
            if not key:
                continue
            if not key.startswith("resources."):
                raise SystemExit(
                    f"error: config_key must start with resources.: {key!r}"
                )
            short = key.split(".", 1)[1]
            resources[short] = info.get("default")
    return resources


def build_samples(profile):
    """Return sample rows as ordered dicts (Sample names + model columns)."""
    model_names = [m["name"] for m in profile["models"]]
    rows = []
    for row in profile["samples"]:
        entry = {"Sample names": str(row["sample"])}
        for mname in model_names:
            entry[mname] = str(row[mname])
        rows.append(entry)
    return rows, model_names


def simulate_counts(profile):
    """Create deterministic positive integer counts for the fixture."""
    rng = random.Random(int(profile.get("seed", 20261218)))
    n_genes = int(profile["n_genes"])
    genes = [f"BENCH{g:04d}" for g in range(1, n_genes + 1)]
    base_levels = [math.exp(rng.uniform(math.log(300.0), math.log(4000.0))) for _ in genes]
    gene_factors = [math.exp(rng.gauss(0.0, 0.20)) for _ in genes]
    sample_names = [str(s["sample"]) for s in profile["samples"]]
    model_names = [m["name"] for m in profile["models"]]

    # Determine per-model high group(s) and add moderate signal to a block of
    # genes so inferential methods and gene-set analysis have something to fit.
    model_effect = {}
    for m_idx, mname in enumerate(model_names):
        levels = sorted({str(s[mname]).strip() for s in profile["samples"]})
        high = levels[-1]
        is_condition = mname == "Condition"
        effects = {}
        for g_idx in range(n_genes):
            if is_condition and g_idx < 10:
                effects[g_idx] = 4.0
            elif is_condition and 10 <= g_idx < 20:
                effects[g_idx] = 0.25
            elif not is_condition and 20 + (m_idx % 3) * 10 <= g_idx < 30 + (m_idx % 3) * 10:
                effects[g_idx] = 1.6
            else:
                effects[g_idx] = 1.0
        model_effect[mname] = (high, effects)

    counts = {}
    for s_idx, sample in enumerate(profile["samples"]):
        sname = str(sample["sample"])
        lib = rng.uniform(0.85, 1.20)
        values = []
        for g_idx, gene in enumerate(genes):
            mu = base_levels[g_idx] * gene_factors[g_idx] * lib
            for mname in model_names:
                high, effects = model_effect[mname]
                if str(sample[mname]).strip() == high:
                    mu *= effects[g_idx]
            noise = math.exp(rng.gauss(0.0, 0.12))
            count = int(round(mu * noise))
            values.append((gene, max(1, count)))
        counts[sname] = values
    return genes, sample_names, counts


def build_gene_sets(profile, genes):
    explicit_sets = profile.get("gene_sets")
    rows = []
    if isinstance(explicit_sets, list) and explicit_sets:
        for gs in explicit_sets:
            term_id = str(gs["term_id"])
            term_name = str(gs.get("term_name", term_id))
            start = int(gs["start"])
            size = int(gs["size"])
            if start < 0 or size < 1 or start + size > len(genes):
                raise SystemExit(
                    f"error: gene set {term_id!r} range {start}..{start + size} exceeds "
                    f"n_genes={len(genes)}"
                )
            for gene in genes[start:start + size]:
                rows.append((term_id, term_name, gene))
        return rows
    n_sets = int(profile.get("n_sets", 1))
    set_size = min(int(profile.get("set_size", 5)), len(genes))
    for i in range(n_sets):
        term_id = f"BENCH_SET_{i + 1:02d}"
        term_name = f"Synthetic benchmark set {i + 1}"
        start = (i * max(1, set_size // 2)) % len(genes)
        for j in range(set_size):
            gene = genes[(start + j) % len(genes)]
            rows.append((term_id, term_name, gene))
    return rows


def build_annotation(genes):
    rows = []
    for i, gene in enumerate(genes, start=1):
        rows.append({
            "gene_id": gene,
            "symbol": f"S{gene[-4:]}",
            "description": f"Synthetic benchmark gene {i}",
            "biotype": "protein_coding",
            "entrez": str(900000 + i),
        })
    return rows


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")


def _link_or_copy(src, dest, link_mode):
    if dest.exists() or dest.is_symlink():
        if dest.is_dir() and not dest.is_symlink():
            shutil.rmtree(dest)
        else:
            dest.unlink()
    if link_mode in ("auto", "symlink"):
        try:
            os.symlink(src, dest, target_is_directory=src.is_dir())
            return
        except OSError:
            if link_mode == "symlink":
                raise
    if src.is_dir():
        shutil.copytree(
            src, dest,
            ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", ".DS_Store"),
        )
    else:
        shutil.copy2(src, dest)


def build_fixture_config(profile, resource_defaults):
    models = [{"name": m["name"], "slug": m["slug"]} for m in profile["models"]]
    steps = {
        "prepare": False,
        "de": False,
        "heatmaps": False,
        "indetails": False,
        "kegg_viz": False,
        "summaries": False,
        "wgcna": False,
        "modern_de": True,
        "de_comparison": True,
        "enrichplot_viz": True,
        "cross_model": True,
        "annotation_coverage": False,
        "qc": True,
        "reports": True,
        "run_manifest": True,
    }
    cfg = {
        "species": "benchmark",
        "organism": {
            "profile": "custom",
            "code": ANNOTATION_CODE,
            "name": SYNTHETIC_ORGANISM_NAME,
            "legacy": False,
            "msigdb": False,
            "wikipathways": None,
            "ensembl": {"source": "none"},
            "kegg": {"code": None, "mode": "none"},
            "gene_sets": [GENE_SET_COLLECTION],
        },
        "results_dir": "results",
        "log_dir": "logs",
        "samples": "config/samples.tsv",
        "counts": {
            "dir": "data/counts",
            "suffix": ".txt",
            "table": None,
            "fractional_policy": "reject",
        },
        "models": models,
        "steps": steps,
        "modern_de": {
            "features": list(profile["features"]),
            "gene_sets": [GENE_SET_COLLECTION],
        },
        "resources": resource_config_from_defaults(resource_defaults),
    }
    return cfg


def generate_project(profile_arg, out_dir, link_mode="auto", force=False):
    """Write a runnable synthetic benchmark project into out_dir.

    Returns the project directory (Path).  Deterministic for a given profile.
    """
    profile, profile_path = load_profile(profile_arg)
    out = Path(out_dir)
    if out.exists() and any(out.iterdir()) and not force:
        raise SystemExit(
            f"error: output directory exists and is not empty: {out} "
            "(use --force to overwrite generated fixture files)"
        )
    out.mkdir(parents=True, exist_ok=True)
    _, resource_defaults = load_resource_defaults()

    # Workflow code first (old mtimes preserved by copy2/symlink), then inputs,
    # then the annotation manifest last so Snakemake considers the synthetic
    # annotation_resources up to date and does not attempt network downloads.
    for item in CODE_ITEMS:
        src = REPO_ROOT / item
        if not src.exists():
            raise SystemExit(f"error: required workflow path not found: {src}")
        _link_or_copy(src, out / item, link_mode)

    (out / "config").mkdir(parents=True, exist_ok=True)
    samples_rows, model_names = build_samples(profile)
    header = ["Sample names"] + model_names
    write_tsv(
        out / "config" / "samples.tsv", header,
        [[row[h] for h in header] for row in samples_rows],
    )

    genes, _sample_names, counts = simulate_counts(profile)
    counts_dir = out / "data" / "counts"
    counts_dir.mkdir(parents=True, exist_ok=True)
    for sname, rows in counts.items():
        # Per-sample count files are two-column headerless TSV (count_io.R).
        with open(counts_dir / f"{sname}.txt", "w", encoding="utf-8", newline="\n") as fh:
            for gene, count in rows:
                fh.write(f"{gene}\t{count}\n")

    cfg = build_fixture_config(profile, resource_defaults)
    (out / "config" / "config.yaml").write_text(
        yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True),
        encoding="utf-8", newline="\n",
    )

    cache_dir = out / "resources" / "annotation_cache" / ANNOTATION_CODE
    sets_dir = cache_dir / "sets"
    sets_dir.mkdir(parents=True, exist_ok=True)
    ann_rows = build_annotation(genes)
    ann_header = ["gene_id", "symbol", "description", "biotype", "entrez"]
    write_tsv(
        cache_dir / "annotation.tsv", ann_header,
        [[row[h] for h in ann_header] for row in ann_rows],
    )
    gene_set_rows = build_gene_sets(profile, genes)
    # Deterministic gzip header (mtime=0) so regenerated fixtures are
    # byte-identical for the same profile (issue #55).
    with open(sets_dir / f"{GENE_SET_COLLECTION}.tsv.gz", "wb") as raw_fh:
        with gzip.GzipFile(fileobj=raw_fh, mode="wb", mtime=0) as gz_fh:
            with io.TextIOWrapper(gz_fh, encoding="utf-8", newline="\n") as fh:
                fh.write("term_id\tterm_name\tgene_id\n")
                for term_id, term_name, gene in gene_set_rows:
                    fh.write(f"{term_id}\t{term_name}\t{gene}\n")

    profile_meta = {
        "profile_key": "custom",
        "code": ANNOTATION_CODE,
        "name": SYNTHETIC_ORGANISM_NAME,
        "kingdom": "custom",
        "legacy": False,
        "msigdb": False,
        "wikipathways": None,
        "gene_sets": [GENE_SET_COLLECTION],
    }
    (cache_dir / "organism_profile.json").write_text(
        json.dumps(profile_meta, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n",
    )
    manifest = {
        "step": "annotation_resources",
        "organism": SYNTHETIC_ORGANISM_NAME,
        "code": ANNOTATION_CODE,
        "source": "synthetic benchmark fixture (offline; no downloads)",
        "gene_sets": [GENE_SET_COLLECTION],
        "collections": {
            GENE_SET_COLLECTION: {
                "status": "ok (synthetic benchmark fixture)",
                "source": "benchmarks/run_fixture.py",
            }
        },
        "files": ["annotation.tsv", "sets/bench_sets.tsv.gz"],
        "file_sizes": {
            "annotation.tsv": (cache_dir / "annotation.tsv").stat().st_size,
            "sets/bench_sets.tsv.gz": (sets_dir / f"{GENE_SET_COLLECTION}.tsv.gz").stat().st_size,
        },
    }
    # Written last so it is newer than config.yaml and workflow inputs.
    (cache_dir / "annotation.manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n",
    )

    fixture_meta = {
        "schema_version": 1,
        "kind": "rtrans_benchmark_fixture",
        "profile": profile["name"],
        "profile_source": str(profile_path),
        "description": profile.get("description", ""),
        "seed": profile.get("seed"),
        "n_samples": len(samples_rows),
        "n_models": len(model_names),
        "n_genes": len(genes),
        "models": models_or_names(profile),
        "features": list(profile["features"]),
        "annotation_cache": str(Path("resources") / "annotation_cache" / ANNOTATION_CODE),
        "note": (
            "Synthetic offline fixture. Run Snakemake from this project directory; "
            "benchmark files appear under logs/benchmarks/."
        ),
    }
    (out / "benchmark_fixture.json").write_text(
        json.dumps(fixture_meta, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n",
    )
    return out


def models_or_names(profile):
    return [{"name": m["name"], "slug": m["slug"]} for m in profile["models"]]


def build_snakemake_args(project_dir, cores=1, target="all",
                         benchmark_extended=True, extra_args=()):
    """Build the Snakemake command line for running a fixture project.

    The command is expected to run with cwd=project_dir (where Snakefile lives).
    """
    args = [
        "snakemake",
        "--snakefile", "Snakefile",
        "--cores", str(int(cores)),
    ]
    if benchmark_extended:
        args.append("--benchmark-extended")
    args.extend(str(a) for a in extra_args)
    if target:
        args.append(str(target))
    return args


def run_fixture(profile_arg, out_dir, cores=1, target="all",
                extra_args=(), force_generate=False, link_mode="auto",
                benchmark_extended=True, summarize=True,
                snakemake_executable="snakemake"):
    """Generate (if needed) and run Snakemake for one fixture project."""
    out = Path(out_dir)
    if out.exists() and (out / "config" / "config.yaml").exists() and not force_generate:
        meta_path = out / "benchmark_fixture.json"
        if meta_path.exists():
            try:
                existing = json.loads(meta_path.read_text(encoding="utf-8"))
                requested, _ = load_profile(profile_arg)
                if existing.get("profile") != requested.get("name"):
                    raise SystemExit(
                        f"error: {out} contains profile {existing.get('profile')!r}, "
                        f"requested {requested.get('name')!r}; use a new --out-dir "
                        "or --force-generate"
                    )
            except SystemExit:
                raise
            except Exception:
                pass
    else:
        out = generate_project(profile_arg, out, link_mode=link_mode,
                               force=force_generate)
    args = build_snakemake_args(
        out, cores=cores, target=target,
        benchmark_extended=benchmark_extended, extra_args=extra_args,
    )
    args[0] = str(snakemake_executable)
    print("Running:", " ".join(args), "(cwd=%s)" % out)
    proc = subprocess.run(args, cwd=str(out))
    if proc.returncode != 0:
        return proc.returncode
    if summarize:
        summary_cmd = [
            sys.executable,
            str(REPO_ROOT / "workflow" / "scripts" / "summarize_benchmarks.py"),
            "--benchmarks-dir", str(out / "logs" / "benchmarks"),
            "--out-dir", str(out / "logs" / "benchmarks" / "summary"),
            "--config", str(out / "config" / "config.yaml"),
        ]
        print("Summarizing:", " ".join(summary_cmd))
        proc_sum = subprocess.run(summary_cmd)
        if proc_sum.returncode != 0:
            return proc_sum.returncode
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    gen = sub.add_parser("generate", help="Generate a synthetic fixture project")
    gen.add_argument("--profile", required=True,
                     help="Profile name (descriptive/replicated/many_model) or YAML path")
    gen.add_argument("--out-dir", required=True, help="Fixture project directory")
    gen.add_argument("--link-mode", choices=("auto", "copy", "symlink"), default="auto",
                     help="How to provide Snakefile/workflow/reports (default: auto)")
    gen.add_argument("--force", action="store_true",
                     help="Overwrite an existing non-empty output directory")

    run = sub.add_parser("run", help="Generate (if needed) and run Snakemake")
    run.add_argument("--profile", required=True)
    run.add_argument("--out-dir", required=True)
    run.add_argument("--cores", type=int, default=1)
    run.add_argument("--target", default="all",
                     help="Snakemake target (default: all; excludes benchmark_summary)")
    run.add_argument("--extra-arg", action="append", default=[],
                     help="Additional Snakemake argument (repeatable)")
    run.add_argument("--force-generate", action="store_true",
                     help="Regenerate fixture files even if config.yaml exists")
    run.add_argument("--link-mode", choices=("auto", "copy", "symlink"), default="auto")
    run.add_argument("--no-benchmark-extended", action="store_true",
                     help="Do not pass --benchmark-extended to Snakemake")
    run.add_argument("--no-summarize", action="store_true",
                     help="Do not run summarize_benchmarks.py after a successful run")
    run.add_argument("--snakemake", default="snakemake",
                     help="Snakemake executable (default: snakemake)")

    args = parser.parse_args(argv)
    if args.command == "generate":
        out = generate_project(
            args.profile, args.out_dir, link_mode=args.link_mode, force=args.force
        )
        print(f"Generated {args.profile} benchmark fixture: {out}")
        return 0
    if args.command == "run":
        return run_fixture(
            args.profile, args.out_dir, cores=args.cores, target=args.target,
            extra_args=args.extra_arg, force_generate=args.force_generate,
            link_mode=args.link_mode,
            benchmark_extended=not args.no_benchmark_extended,
            summarize=not args.no_summarize,
            snakemake_executable=args.snakemake,
        )
    parser.error("unknown command")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
