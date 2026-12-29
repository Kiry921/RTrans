"""Checksummed export/import of annotation resources (issue #37).

An annotation bundle is a single deterministic tar.gz archive with::

    bundle.json
    files/resources/annotation_cache/<code>/...
    files/resources/annotation_cache/_raw/<source downloads + .meta.json>
    files/resources/wikipathways/<gmt + .meta.json>   (when referenced)

``bundle.json`` records SHA-256 and byte size of every payload file plus a
``content_sha256`` digest over the sorted (path, sha256, bytes) inventory.
Export verifies the annotation manifest's own collection checksums; import
verifies the archive inventory, the manifest checksums and writes files
atomically so a clean cache can be recreated offline without network access.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import tarfile
import tempfile
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

BUNDLE_SCHEMA = "rtrans.annotation_bundle/v1"
BUNDLE_JSON = "bundle.json"
FILES_PREFIX = "files/"
ALLOWED_PATH_ROOTS = ("resources/", "inputs/", "annotations/")
_CHUNK = 1024 * 1024


class AnnotationBundleError(RuntimeError):
    """Raised for invalid bundles, missing files or integrity mismatches."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(_CHUNK), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def content_digest(entries: list[dict]) -> str:
    """Digest over the sorted file inventory (path, sha256, bytes)."""
    h = hashlib.sha256()
    for ent in sorted(entries, key=lambda e: e["path"]):
        h.update(str(ent["path"]).encode("utf-8"))
        h.update(b"\0")
        h.update(str(ent["sha256"]).encode("ascii"))
        h.update(b"\0")
        h.update(str(int(ent["bytes"])).encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _safe_rel_path(path: str) -> str:
    if not isinstance(path, str) or not path.strip():
        raise AnnotationBundleError(f"invalid bundle file path: {path!r}")
    norm = path.replace("\\", "/")
    if norm.startswith("/") or (len(norm) > 1 and norm[1] == ":"):
        raise AnnotationBundleError(f"absolute path not allowed in bundle: {path!r}")
    parts = PurePosixPath(norm).parts
    if any(part in ("..", "") for part in parts) or "." in parts:
        raise AnnotationBundleError(f"unsafe path in bundle: {path!r}")
    if parts[0] == ".git":
        raise AnnotationBundleError(f"refusing to bundle path under .git: {path!r}")
    return "/".join(parts)


def resolve_organism_code(
    root: Path, organism: str | None = None, code: str | None = None, profile: str | None = None
) -> str:
    root = Path(root)
    if code:
        return str(code).strip().lower()
    key = organism or profile
    if not key:
        raise AnnotationBundleError("--organism/--code is required")
    key_s = str(key).strip()
    cache_root = root / "resources" / "annotation_cache"
    direct = cache_root / key_s.lower() / "annotation.manifest.json"
    if direct.exists():
        return key_s.lower()
    # Resolve through the active organism profiles when analysis_plan is usable.
    try:
        import sys

        scripts = root / "workflow" / "scripts"
        if scripts.exists() and str(scripts) not in sys.path:
            sys.path.insert(0, str(scripts))
        from analysis_plan import find_profile_key, load_organism_profiles  # type: ignore

        profiles = load_organism_profiles(root)
        matched = find_profile_key(profiles, key_s)
        if matched:
            prof = profiles.get(matched) or {}
            return str(prof.get("code") or matched).strip().lower()
    except Exception:
        pass
    # Fall back to searching existing manifests by profile/organism/code.
    if cache_root.exists():
        for manifest_path in sorted(cache_root.glob("*/annotation.manifest.json")):
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except Exception:
                continue
            candidates = {
                str(manifest.get("code") or "").lower(),
                str(manifest.get("organism") or "").lower(),
            }
            if key_s.lower() in candidates:
                return manifest_path.parent.name.lower()
    raise AnnotationBundleError(
        f"cannot resolve organism code for {key_s!r}; use --code <annotation_cache code>"
    )


def manifest_path(root: Path, code: str) -> Path:
    return Path(root) / "resources" / "annotation_cache" / code / "annotation.manifest.json"


def _read_manifest(root: Path, code: str) -> dict:
    path = manifest_path(root, code)
    if not path.is_file():
        raise AnnotationBundleError(f"annotation manifest not found: {path}")
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise AnnotationBundleError(f"cannot parse annotation manifest {path}: {exc}") from exc
    if not isinstance(manifest, dict):
        raise AnnotationBundleError(f"annotation manifest is not a JSON object: {path}")
    return manifest


def _record_source_paths(record) -> list[str]:
    out: list[str] = []
    if isinstance(record, dict):
        for key in ("source_file", "meta_file", "file"):
            val = record.get(key)
            if isinstance(val, str) and val.strip():
                out.append(val.strip())
        for key in ("sources", "provenance"):
            if key in record:
                out.extend(_record_source_paths(record[key]))
    elif isinstance(record, list):
        for item in record:
            out.extend(_record_source_paths(item))
    return out


def manifest_source_files(manifest: dict) -> list[str]:
    """Project-relative paths of external source files recorded in a manifest."""
    paths: list[str] = []
    ann = manifest.get("annotation")
    if isinstance(ann, dict):
        paths.extend(_record_source_paths(ann.get("sources")))
    for section in ("collections", "id_mappings"):
        block = manifest.get(section)
        if not isinstance(block, dict):
            continue
        for ent in block.values():
            if not isinstance(ent, dict):
                continue
            prov = ent.get("provenance")
            if isinstance(prov, dict):
                paths.extend(_record_source_paths(prov.get("sources")))
            paths.extend(
                _record_source_paths(
                    {k: ent.get(k) for k in ("source_file", "source_url") if k in ent}
                )
            )
    seen = []
    for p in paths:
        if p not in seen:
            seen.append(p)
    return seen


def _root_relative(root: Path, value: str) -> str | None:
    p = Path(value)
    if not p.is_absolute():
        rel = value.replace("\\", "/").lstrip("./")
        return rel
    try:
        return p.resolve().relative_to(Path(root).resolve()).as_posix()
    except Exception:
        return None


def verify_manifest_consistency(root: Path, code: str, manifest: dict) -> list[str]:
    """Verify collection/annotation checksums recorded in the manifest."""
    root = Path(root)
    errors: list[str] = []
    cache_dir = root / "resources" / "annotation_cache" / code
    ann = manifest.get("annotation")
    ann_tsv = cache_dir / "annotation.tsv"
    if isinstance(ann, dict) and ann.get("sha256"):
        if not ann_tsv.is_file():
            errors.append(f"manifest records annotation.tsv sha256 but file is missing: {ann_tsv}")
        else:
            actual = sha256_file(ann_tsv)
            if actual != str(ann["sha256"]).lower():
                errors.append(
                    f"annotation.tsv checksum mismatch: manifest {ann['sha256']}, actual {actual}"
                )
    collections = manifest.get("collections")
    if isinstance(collections, dict):
        for name, ent in sorted(collections.items()):
            if not isinstance(ent, dict):
                continue
            prov = ent.get("provenance")
            if not isinstance(prov, dict):
                continue
            rel = prov.get("collection_file")
            expected = prov.get("collection_sha256")
            if not rel or not expected:
                continue
            path = cache_dir / str(rel)
            if not path.is_file():
                errors.append(
                    f"manifest collection {name!r} records {rel} sha256 but file is missing"
                )
                continue
            actual = sha256_file(path)
            if actual != str(expected).lower():
                errors.append(
                    f"collection {name!r} checksum mismatch for {rel}: "
                    f"manifest {expected}, actual {actual}"
                )
    mappings = manifest.get("id_mappings")
    if isinstance(mappings, dict):
        for mid, ent in sorted(mappings.items()):
            if not isinstance(ent, dict):
                continue
            prov = ent.get("provenance")
            if not isinstance(prov, dict):
                continue
            rel = prov.get("collection_file")
            expected = prov.get("collection_sha256")
            if not rel or not expected:
                continue
            path = cache_dir / str(rel)
            if not path.is_file():
                errors.append(f"manifest id_mapping {mid!r} records {rel} but file is missing")
                continue
            actual = sha256_file(path)
            if actual != str(expected).lower():
                errors.append(
                    f"id_mapping {mid!r} checksum mismatch for {rel}: "
                    f"manifest {expected}, actual {actual}"
                )
    return errors


def collect_export_files(root: Path, code: str) -> tuple[dict, list[dict], list[str]]:
    """Return (manifest, file entries, warnings) for an annotation bundle."""
    root = Path(root)
    manifest = _read_manifest(root, code)
    errors = verify_manifest_consistency(root, code, manifest)
    if errors:
        raise AnnotationBundleError("; ".join(errors))
    cache_dir = root / "resources" / "annotation_cache" / code
    files: dict[str, str] = {}

    def add_file(path: Path, role: str, required: bool = False) -> None:
        if not path.is_file():
            if required:
                raise AnnotationBundleError(f"required bundle file not found: {path}")
            return
        try:
            rel = path.resolve().relative_to(root.resolve()).as_posix()
        except Exception:
            if required:
                raise AnnotationBundleError(f"file is outside project root: {path}")
            return
        rel = _safe_rel_path(rel)
        if not rel.startswith(ALLOWED_PATH_ROOTS):
            if required:
                raise AnnotationBundleError(f"refusing to bundle file outside resources/: {rel}")
            return
        if rel not in files:
            files[rel] = role

    for path in sorted(cache_dir.rglob("*")):
        if path.is_file():
            add_file(path, "annotation_cache", required=True)
    if manifest_path(root, code).resolve().relative_to(root.resolve()).as_posix() not in files:
        add_file(manifest_path(root, code), "annotation_cache", required=True)

    warnings: list[str] = []
    for raw in manifest_source_files(manifest):
        rel = _root_relative(root, raw)
        if rel is None:
            warnings.append(f"source outside project root not bundled: {raw}")
            continue
        rel_safe = _safe_rel_path(rel)
        path = root / rel_safe
        if not path.is_file():
            if rel_safe.startswith("resources/annotation_cache/_raw/"):
                raise AnnotationBundleError(
                    f"manifest references missing raw source file: {rel_safe}"
                )
            warnings.append(f"manifest source file not found (not bundled): {rel_safe}")
            continue
        if not rel_safe.startswith(ALLOWED_PATH_ROOTS):
            warnings.append(f"source outside resources/ not bundled: {rel_safe}")
            continue
        add_file(path, "raw_source", required=True)
        sidecar = Path(str(path) + ".meta.json")
        if sidecar.is_file():
            add_file(sidecar, "download_meta", required=False)

    entries = []
    for rel in sorted(files):
        path = root / rel
        entries.append(
            {
                "path": rel,
                "sha256": sha256_file(path),
                "bytes": path.stat().st_size,
                "role": files[rel],
            }
        )
    return manifest, entries, warnings


def export_bundle(root: Path, code: str, out_path: Path, force: bool = False) -> dict:
    root = Path(root)
    out_path = Path(out_path)
    if out_path.exists() and not force:
        raise AnnotationBundleError(f"output bundle already exists: {out_path} (use --force)")
    manifest, entries, warnings = collect_export_files(root, code)
    content_sha = content_digest(entries)
    bundle_meta = {
        "schema": BUNDLE_SCHEMA,
        "created_utc": _utc_now(),
        "organism": {
            "code": code,
            "profile": manifest.get("organism"),
            "name": manifest.get("name"),
        },
        "source_manifest": {
            "path": f"resources/annotation_cache/{code}/annotation.manifest.json",
            "sha256": sha256_file(manifest_path(root, code)),
            "created": manifest.get("created"),
        },
        "pins": manifest.get("pins"),
        "tool": {
            "exporter": "bin/rtrans-annotation-bundle.py",
            "bundle_schema": BUNDLE_SCHEMA,
        },
        "files": entries,
        "file_count": len(entries),
        "total_bytes": sum(int(e["bytes"]) for e in entries),
        "content_sha256": content_sha,
        "warnings": warnings,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_out = out_path.with_name(out_path.name + ".tmp")
    try:
        with open(tmp_out, "wb") as raw_fh:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz:
                with tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tar:
                    meta_bytes = (_canonical_json(bundle_meta) + "\n").encode("utf-8")
                    ti = tarfile.TarInfo(BUNDLE_JSON)
                    ti.size = len(meta_bytes)
                    ti.mtime = 0
                    ti.mode = 0o644
                    tar.addfile(ti, io.BytesIO(meta_bytes))
                    for ent in entries:
                        src = root / ent["path"]
                        arcname = FILES_PREFIX + ent["path"]
                        ti = tar.gettarinfo(str(src), arcname=arcname)
                        ti.mtime = 0
                        ti.uid = 0
                        ti.gid = 0
                        ti.uname = ""
                        ti.gname = ""
                        with open(src, "rb") as fh:
                            tar.addfile(ti, fh)
        os.replace(tmp_out, out_path)
    finally:
        if tmp_out.exists():
            tmp_out.unlink()
    return {
        "ok": True,
        "bundle": str(out_path),
        "bundle_sha256": sha256_file(out_path),
        "organism": code,
        "file_count": len(entries),
        "total_bytes": sum(int(e["bytes"]) for e in entries),
        "content_sha256": content_sha,
        "warnings": warnings,
    }


def _validate_bundle_meta(meta) -> None:
    if not isinstance(meta, dict):
        raise AnnotationBundleError("bundle.json is not a JSON object")
    if meta.get("schema") != BUNDLE_SCHEMA:
        raise AnnotationBundleError(
            f"unsupported bundle schema {meta.get('schema')!r} (expected {BUNDLE_SCHEMA})"
        )
    files = meta.get("files")
    if not isinstance(files, list) or not files:
        raise AnnotationBundleError("bundle.json has no files inventory")
    seen = set()
    total = 0
    for ent in files:
        if not isinstance(ent, dict):
            raise AnnotationBundleError("bundle.json file entry must be an object")
        rel = _safe_rel_path(ent.get("path"))
        if rel in seen:
            raise AnnotationBundleError(f"duplicate file path in bundle: {rel}")
        if not rel.startswith(ALLOWED_PATH_ROOTS):
            raise AnnotationBundleError(f"bundle file path is outside allowed roots: {rel}")
        seen.add(rel)
        sha = str(ent.get("sha256") or "").lower()
        if len(sha) != 64 or any(c not in "0123456789abcdef" for c in sha):
            raise AnnotationBundleError(f"invalid sha256 for bundle file {rel}")
        size = ent.get("bytes")
        if not isinstance(size, int) or isinstance(size, bool) or size < 0:
            raise AnnotationBundleError(f"invalid byte size for bundle file {rel}")
        total += size
    if int(meta.get("file_count", -1)) != len(files):
        raise AnnotationBundleError("bundle.json file_count does not match files inventory")
    if int(meta.get("total_bytes", -1)) != total:
        raise AnnotationBundleError("bundle.json total_bytes does not match files inventory")
    if str(meta.get("content_sha256") or "").lower() != content_digest(files):
        raise AnnotationBundleError("bundle.json content_sha256 mismatch")


def _validate_bundled_manifest(entries: list[dict], meta: dict) -> None:
    by_path = {e["path"]: e for e in entries}
    src = meta.get("source_manifest")
    if not isinstance(src, dict) or not src.get("path"):
        raise AnnotationBundleError("bundle.json source_manifest is missing")
    mpath = _safe_rel_path(src["path"])
    if mpath not in by_path:
        raise AnnotationBundleError(f"bundle does not contain annotation manifest {mpath}")
    expected = str(src.get("sha256") or "").lower()
    if expected and by_path[mpath]["sha256"] != expected:
        raise AnnotationBundleError(
            f"bundled annotation manifest sha256 mismatch: {by_path[mpath]['sha256']} != {expected}"
        )


def verify_bundle(bundle_path: Path, extract_dir: Path | None = None) -> dict:
    """Verify archive inventory and checksums; optionally extract verified files."""
    bundle_path = Path(bundle_path)
    if not bundle_path.is_file():
        raise AnnotationBundleError(f"bundle not found: {bundle_path}")
    try:
        tar = tarfile.open(bundle_path, mode="r:gz")
    except Exception as exc:
        raise AnnotationBundleError(f"cannot open bundle {bundle_path}: {exc}") from exc
    with tar:
        members = []
        for m in tar.getmembers():
            if not m.isfile():
                raise AnnotationBundleError(f"unsupported archive member type: {m.name}")
            members.append(m)
        by_name = {}
        for m in members:
            if m.name in by_name:
                raise AnnotationBundleError(f"duplicate archive member: {m.name}")
            by_name[m.name] = m
        if BUNDLE_JSON not in by_name:
            raise AnnotationBundleError("bundle.json is missing from archive")
        meta_bytes = tar.extractfile(by_name[BUNDLE_JSON]).read()
        try:
            meta = json.loads(meta_bytes.decode("utf-8"))
        except Exception as exc:
            raise AnnotationBundleError(f"cannot parse bundle.json: {exc}") from exc
        _validate_bundle_meta(meta)
        expected_files = {e["path"]: e for e in meta["files"]}
        expected_members = {FILES_PREFIX + p for p in expected_files}
        extra = sorted(set(by_name) - expected_members - {BUNDLE_JSON})
        if extra:
            raise AnnotationBundleError(f"unexpected archive members: {extra[:5]}")
        missing = sorted(expected_members - set(by_name))
        if missing:
            raise AnnotationBundleError(f"archive is missing listed files: {missing[:5]}")
        verified = []
        out_root = Path(extract_dir) if extract_dir is not None else None
        for rel, ent in sorted(expected_files.items()):
            member = by_name[FILES_PREFIX + rel]
            if member.size != ent["bytes"]:
                raise AnnotationBundleError(
                    f"size mismatch for {rel}: archive {member.size}, manifest {ent['bytes']}"
                )
            fh = tar.extractfile(member)
            if fh is None:
                raise AnnotationBundleError(f"cannot read archive member for {rel}")
            h = hashlib.sha256()
            target = None
            tfh = None
            if out_root is not None:
                target = out_root / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                tfh = open(target, "wb")
            try:
                while True:
                    chunk = fh.read(_CHUNK)
                    if not chunk:
                        break
                    h.update(chunk)
                    if tfh is not None:
                        tfh.write(chunk)
            finally:
                if tfh is not None:
                    tfh.close()
            actual = h.hexdigest()
            if actual != ent["sha256"]:
                raise AnnotationBundleError(
                    f"sha256 mismatch for bundled file {rel}: archive {actual}, manifest {ent['sha256']}"
                )
            verified.append(ent)
        _validate_bundled_manifest(verified, meta)
        # Verify collection/annotation checksums recorded in the bundled manifest.
        mpath = _safe_rel_path(meta["source_manifest"]["path"])
        if out_root is not None:
            try:
                manifest = json.loads((out_root / mpath).read_text(encoding="utf-8"))
            except Exception as exc:
                raise AnnotationBundleError(
                    f"cannot parse bundled annotation manifest: {exc}"
                ) from exc
        else:
            try:
                manifest = json.loads(
                    tar.extractfile(by_name[FILES_PREFIX + mpath]).read().decode("utf-8")
                )
            except Exception as exc:
                raise AnnotationBundleError(
                    f"cannot parse bundled annotation manifest: {exc}"
                ) from exc
        errors = _verify_manifest_against_inventory(manifest, verified, mpath)
        if errors:
            raise AnnotationBundleError("; ".join(errors))
    return {
        "ok": True,
        "schema": meta["schema"],
        "organism": meta.get("organism") or {},
        "created_utc": meta.get("created_utc"),
        "file_count": meta["file_count"],
        "total_bytes": meta["total_bytes"],
        "content_sha256": meta["content_sha256"],
        "pins": meta.get("pins"),
        "warnings": meta.get("warnings") or [],
        "meta": meta,
    }


def _verify_manifest_against_inventory(
    manifest: dict, entries: list[dict], manifest_rel: str
) -> list[str]:
    errors: list[str] = []
    by_path = {e["path"]: e["sha256"] for e in entries}
    cache_rel = PurePosixPath(manifest_rel).parent.as_posix()
    ann = manifest.get("annotation")
    if isinstance(ann, dict) and ann.get("sha256"):
        ann_rel = f"{cache_rel}/annotation.tsv"
        actual = by_path.get(ann_rel)
        if actual != str(ann["sha256"]).lower():
            errors.append(
                f"bundled annotation.tsv checksum mismatch: manifest {ann['sha256']}, bundle {actual}"
            )
    for section in ("collections", "id_mappings"):
        block = manifest.get(section)
        if not isinstance(block, dict):
            continue
        for name, ent in sorted(block.items()):
            if not isinstance(ent, dict):
                continue
            prov = ent.get("provenance")
            if not isinstance(prov, dict):
                continue
            rel = prov.get("collection_file")
            expected = prov.get("collection_sha256")
            if not rel or not expected:
                continue
            full_rel = _safe_rel_path(f"{cache_rel}/{rel}")
            actual = by_path.get(full_rel)
            if actual != str(expected).lower():
                errors.append(
                    f"bundled {section} {name!r} checksum mismatch for {full_rel}: "
                    f"manifest {expected}, bundle {actual}"
                )
    return errors


def import_bundle(
    root: Path, bundle_path: Path, code: str | None = None, force: bool = False
) -> dict:
    """Verify and import an annotation bundle into ``root`` (offline capable)."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(tempfile.mkdtemp(prefix=".tmp-annotation-bundle-", dir=str(root)))
    try:
        info = verify_bundle(bundle_path, extract_dir=tmp_dir)
        meta = info["meta"]
        bundle_code = str((meta.get("organism") or {}).get("code") or "").lower()
        if code and bundle_code and code.lower() != bundle_code:
            raise AnnotationBundleError(
                f"bundle organism code {bundle_code!r} does not match --code {code!r}"
            )
        entries = meta["files"]
        imported = 0
        skipped = 0
        for ent in entries:
            rel = ent["path"]
            src = tmp_dir / rel
            dest = root / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists():
                if dest.is_file() and sha256_file(dest) == ent["sha256"]:
                    skipped += 1
                    continue
                if not force:
                    raise AnnotationBundleError(
                        f"destination already exists with different content: {dest} "
                        "(use --force to overwrite)"
                    )
            os.replace(src, dest)
            imported += 1
        return {
            "ok": True,
            "bundle": str(bundle_path),
            "organism": bundle_code,
            "imported": imported,
            "skipped_identical": skipped,
            "file_count": len(entries),
            "content_sha256": meta["content_sha256"],
            "warnings": meta.get("warnings") or [],
        }
    finally:
        import shutil

        shutil.rmtree(tmp_dir, ignore_errors=True)
