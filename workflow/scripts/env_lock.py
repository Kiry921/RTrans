"""Validation helpers for the pinned conda environment lockfile (issue #36).

The production environment is described by ``workflow/envs/rtrans.yaml`` and
materialised as an explicit, platform-specific conda lockfile
(``workflow/envs/rtrans.lock.linux-64.txt``).  An explicit lockfile lists exact
package URLs (channel, subdir, version, build and archive extension), so it can
be recreated offline from a package mirror and byte-for-byte audited by SHA-256.

This module is deliberately dependency-light (only ``PyYAML``) and is shared
by ``bin/check_env_lock.py``, CI, tests and ``workflow/scripts/run_manifest.py``
so the run manifest records the same lockfile path/hash that CI validates.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path
from urllib.parse import urlparse

import yaml

DEFAULT_ENV_REL = "workflow/envs/rtrans.yaml"
DEFAULT_LOCK_REL = "workflow/envs/rtrans.lock.linux-64.txt"
DEFAULT_PLATFORM = "linux-64"
ALLOWED_SUBDIRS = ("linux-64", "noarch")
ALLOWED_ARCHIVE_SUFFIXES = (".conda", ".tar.bz2")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path | str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _version_key(version: str) -> tuple:
    """Approximate conda version ordering for simple comparison constraints."""
    parts = []
    for token in re.split(r"[._+\-]", str(version)):
        if token.isdigit():
            parts.append((0, int(token), ""))
        else:
            parts.append((1, 0, token))
    return tuple(parts)


def _parse_dependency_spec(raw: str) -> dict:
    """Parse a simple conda match spec into name/constraints/channel."""
    spec = str(raw).strip()
    if not spec or spec.startswith("#"):
        return {"raw": raw, "name": "", "constraints": [], "channel": None}
    channel = None
    if "::" in spec:
        channel, spec = spec.split("::", 1)
        channel = channel.strip() or None
    # Strip optional bracket selectors (not used in rtrans.yaml, but keep the
    # parser honest for user overrides by reporting them explicitly below).
    m = re.match(r"^([A-Za-z0-9_.\-]+)\s*(.*)$", spec)
    if not m:
        return {
            "raw": raw,
            "name": spec.lower(),
            "constraints": [],
            "channel": channel,
            "parse_error": True,
        }
    name = m.group(1).lower()
    rest = m.group(2).strip()
    constraints = []
    if rest:
        for token in rest.split(","):
            token = token.strip()
            if not token:
                continue
            cm = re.match(r"^(==|=|>=|<=|>|<|!=)\s*(.+)$", token)
            if not cm:
                constraints.append(("unsupported", token))
            else:
                constraints.append((cm.group(1), cm.group(2).strip()))
    return {
        "raw": raw,
        "name": name,
        "constraints": constraints,
        "channel": channel,
    }


def parse_env_yaml(text: str) -> dict:
    """Parse the conda environment YAML into channels and dependency specs."""
    errors = []
    try:
        data = yaml.safe_load(text) or {}
    except Exception as exc:
        return {
            "channels": [],
            "dependencies": [],
            "specs": [],
            "errors": [f"cannot parse environment YAML: {exc}"],
        }
    if not isinstance(data, dict):
        return {
            "channels": [],
            "dependencies": [],
            "specs": [],
            "errors": ["environment YAML must be a mapping"],
        }
    channels = [str(c).strip() for c in (data.get("channels") or []) if str(c).strip()]
    raw_deps = data.get("dependencies") or []
    if not isinstance(raw_deps, list):
        return {
            "channels": channels,
            "dependencies": [],
            "specs": [],
            "errors": ["environment YAML dependencies must be a list"],
        }
    dependencies: list[object] = []
    specs: list[dict] = []
    for dep in raw_deps:
        if isinstance(dep, str):
            dependencies.append(dep)
            spec = _parse_dependency_spec(dep)
            if spec.get("parse_error"):
                errors.append(f"cannot parse dependency spec {dep!r}")
            specs.append(spec)
        elif isinstance(dep, dict):
            # e.g. `- pip: [...]`: preserve for reporting but conda lockfile
            # validation does not cover pip sub-environments.
            dependencies.append(dep)
            specs.append(
                {
                    "raw": dep,
                    "name": "",
                    "constraints": [],
                    "channel": None,
                    "unsupported_mapping": True,
                }
            )
            errors.append(f"unsupported non-conda dependency mapping in environment YAML: {dep!r}")
        else:
            errors.append(f"invalid dependency entry: {dep!r}")
    return {
        "channels": channels,
        "dependencies": dependencies,
        "specs": specs,
        "errors": errors,
    }


def _split_explicit_filename(filename: str) -> tuple[str, str, str] | None:
    for suffix in ALLOWED_ARCHIVE_SUFFIXES:
        if filename.endswith(suffix):
            stem = filename[: -len(suffix)]
            break
    else:
        return None
    parts = stem.rsplit("-", 2)
    if len(parts) != 3 or not all(parts):
        return None
    return parts[0], parts[1], parts[2]


def parse_explicit_lock(text: str) -> dict:
    """Parse a conda ``@EXPLICIT`` lockfile into structured package entries."""
    errors = []
    packages = []
    platform = None
    has_explicit = False
    seen_urls = set()
    for lineno, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            m = re.match(r"^#\s*platform:\s*(\S+)\s*$", line)
            if m:
                platform = m.group(1)
            continue
        if line == "@EXPLICIT":
            has_explicit = True
            continue
        if not (line.startswith("https://") or line.startswith("http://")):
            errors.append(f"line {lineno}: invalid explicit lockfile line: {line[:80]!r}")
            continue
        u = urlparse(line)
        parts = [p for p in u.path.split("/") if p]
        if len(parts) < 3:
            errors.append(f"line {lineno}: cannot extract channel/subdir/filename from {line!r}")
            continue
        channel, subdir, filename = parts[-3], parts[-2], parts[-1]
        split = _split_explicit_filename(filename)
        if split is None:
            errors.append(f"line {lineno}: unsupported conda archive filename {filename!r}")
            continue
        name, version, build = split
        if line in seen_urls:
            errors.append(f"line {lineno}: duplicate package URL {line!r}")
            continue
        seen_urls.add(line)
        packages.append(
            {
                "url": line,
                "host": u.netloc,
                "channel": channel,
                "subdir": subdir,
                "filename": filename,
                "name": name,
                "version": version,
                "build": build,
            }
        )
    if not has_explicit:
        errors.append("explicit lockfile is missing @EXPLICIT marker")
    if not packages:
        errors.append("explicit lockfile contains no package URLs")
    return {
        "format": "conda-explicit" if has_explicit else "unknown",
        "platform": platform,
        "packages": packages,
        "package_count": len(packages),
        "channels": sorted({p["channel"] for p in packages}),
        "subdirs": sorted({p["subdir"] for p in packages}),
        "errors": errors,
    }


def _version_satisfies(version: str, op: str, value: str) -> bool:
    version = str(version)
    value = str(value)
    if op in ("=", "=="):
        if value.endswith(".*"):
            prefix = value[:-2]
            return version == prefix or version.startswith(prefix + ".")
        if "*" in value:
            pattern = "^" + re.escape(value).replace("\\*", ".*") + "$"
            return re.match(pattern, version) is not None
        # Conda single '=' is a prefix match (e.g. =3.12 matches 3.12.x);
        # double '==' is exact.
        if op == "=":
            return version == value or version.startswith(value + ".")
        return version == value
    if op == "!=":
        return not _version_satisfies(version, "==", value)
    vk, rk = _version_key(version), _version_key(value)
    if op == ">=":
        return vk >= rk
    if op == "<=":
        return vk <= rk
    if op == ">":
        return vk > rk
    if op == "<":
        return vk < rk
    return False


def validate_env_lock(
    env_text: str, lock_text: str, expected_platform: str = DEFAULT_PLATFORM
) -> dict:
    """Validate that an explicit lock satisfies the environment spec."""
    env = parse_env_yaml(env_text)
    lock = parse_explicit_lock(lock_text)
    issues = list(env.get("errors") or []) + list(lock.get("errors") or [])

    env_channels = [
        c for c in env.get("channels") or [] if c.lower() not in ("nodefaults", "defaults", "none")
    ]
    allowed_channels = set(env_channels)
    for pkg in lock["packages"]:
        if pkg["subdir"] not in ALLOWED_SUBDIRS:
            issues.append(
                f"package {pkg['name']}: unsupported platform subdir {pkg['subdir']!r} "
                f"(expected {expected_platform}/noarch)"
            )
        if pkg["channel"] not in allowed_channels:
            issues.append(
                f"package {pkg['name']}: channel {pkg['channel']!r} is not listed "
                f"in environment channels {env_channels!r}"
            )
    if lock["platform"] != expected_platform:
        issues.append(f"lockfile platform {lock['platform']!r} != expected {expected_platform!r}")
    by_name = {}
    for pkg in lock["packages"]:
        name = pkg["name"].lower()
        if name in by_name:
            issues.append(f"duplicate package {name!r} in explicit lockfile")
            continue
        by_name[name] = pkg

    matched_specs = []
    for spec in env.get("specs") or []:
        if spec.get("unsupported_mapping"):
            continue
        name = spec.get("name") or ""
        if not name:
            continue
        pkg = by_name.get(name)
        if pkg is None:
            issues.append(
                f"environment dependency {spec['raw']!r} ({name}) is missing "
                "from the explicit lockfile"
            )
            continue
        if spec.get("channel") and spec["channel"] not in allowed_channels:
            issues.append(
                f"environment dependency {spec['raw']!r} uses channel "
                f"{spec['channel']!r} not listed in channels"
            )
        for op, value in spec.get("constraints") or []:
            if op == "unsupported":
                issues.append(
                    f"environment dependency {spec['raw']!r} has unsupported "
                    f"version constraint {value!r}"
                )
                continue
            if not _version_satisfies(pkg["version"], op, value):
                issues.append(
                    f"locked {name}=={pkg['version']} does not satisfy "
                    f"environment constraint {spec['raw']!r}"
                )
        matched_specs.append(
            {
                "dependency": spec["raw"],
                "name": name,
                "locked_version": pkg["version"],
                "locked_build": pkg["build"],
            }
        )

    summary = {
        "env_channels": env_channels,
        "lock_format": lock["format"],
        "lock_platform": lock["platform"],
        "lock_sha256": sha256_bytes(lock_text.encode("utf-8")),
        "lock_bytes": len(lock_text.encode("utf-8")),
        "package_count": lock["package_count"],
        "lock_channels": lock["channels"],
        "lock_subdirs": lock["subdirs"],
        "env_dependency_count": len(env.get("specs") or []),
        "matched_dependency_count": len(matched_specs),
        "matched_dependencies": matched_specs,
        "issues": issues,
        "ok": not issues,
    }
    return summary


def validate_env_lock_files(
    env_path: Path | str, lock_path: Path | str, expected_platform: str = DEFAULT_PLATFORM
) -> dict:
    """File-based wrapper around :func:`validate_env_lock`."""
    env_path = Path(env_path)
    lock_path = Path(lock_path)
    issues = []
    env_text = ""
    lock_text = ""
    if not env_path.is_file():
        issues.append(f"environment file not found: {env_path}")
    else:
        env_text = env_path.read_text(encoding="utf-8", errors="replace")
    if not lock_path.is_file():
        issues.append(f"lockfile not found: {lock_path}")
    else:
        lock_text = lock_path.read_text(encoding="utf-8", errors="replace")
    if issues:
        return {
            "env_path": env_path.as_posix(),
            "lock_path": lock_path.as_posix(),
            "lock_sha256": sha256_file(lock_path) if lock_path.is_file() else None,
            "package_count": 0,
            "issues": issues,
            "ok": False,
        }
    summary = validate_env_lock(env_text, lock_text, expected_platform=expected_platform)
    summary["env_path"] = env_path.as_posix()
    summary["lock_path"] = lock_path.as_posix()
    summary["env_sha256"] = sha256_file(env_path)
    summary["lock_sha256"] = sha256_file(lock_path)
    return summary
