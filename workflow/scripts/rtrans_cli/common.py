"""Shared helpers and constants for the ``rtrans`` CLI package (#51/#57)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
_BIN_DIR = _REPO_ROOT / "bin"
_SCRIPTS_DIR = _REPO_ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from compare_runs import _ArgumentParser  # noqa: E402,F401

CHECK_CONFIG = _BIN_DIR / "check_config.py"
CHECK_RESULTS = _BIN_DIR / "check_results.py"
CHECK_RUN = _BIN_DIR / "check_run.py"
ANALYSIS_PLAN_SCRIPT = _SCRIPTS_DIR / "analysis_plan.py"

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_INCOMPATIBLE = 2
EXIT_NOT_FOUND = 127

PLAN_FILENAME = "analysis_plan.json"
RUN_MANIFEST_FILENAME = "run_manifest.json"
RUNS_DIRNAME = "runs"
RUN_INDEX_FILENAME = "index.json"
ACTIVE_RUN_FILENAME = "active_run.json"

CLI_VERSION = (
    "rtrans CLI (issue #51; issues #94-#97; commands: init, validate, doctor, plan, run, "
    "status, report, cache, compare)"
)

_COMMON_CONFIG_HELP = (
    "Base config YAML (default: <root>/config/config.yaml for plan; "
    "repository config/config.yaml for validate)"
)
_COMMON_CONFIGFILE_HELP = "Override config YAML merged over the base config (repeatable)"
_COMMON_ORGANISM_HELP = (
    "Organism profile override (e.g. human, arabidopsis, custom) applied as an "
    "additional config override"
)


def _emit_error(message, *, command=None, as_json=False) -> int:
    msg = str(message)
    if as_json:
        payload = {"ok": False, "error": msg}
        if command:
            payload["command"] = command
        print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))
    else:
        prefix = f"rtrans {command}: error" if command else "rtrans: error"
        sys.stderr.write(f"{prefix}: {msg}\n")
    return EXIT_ERROR


def _yaml_module():
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - dependency error
        raise RuntimeError("PyYAML is required for YAML config handling") from exc
    return yaml


def _load_yaml_mapping(path) -> dict:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"config not found: {p}")
    yaml = _yaml_module()
    try:
        data = yaml.safe_load(p.read_text(encoding="utf-8"))
    except Exception as exc:
        try:
            from config_validation import yaml_error_details

            if isinstance(exc, yaml.YAMLError):
                raise ValueError(yaml_error_details(p, exc)["message"]) from exc
        except ImportError:
            pass
        raise ValueError(
            f"cannot read YAML {p}: {exc} [file={p}]; hint: check YAML syntax/indentation"
        ) from exc
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ValueError(f"{p} must contain a YAML mapping")
    return data


def _write_yaml(path, payload) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    yaml = _yaml_module()
    p.write_text(yaml.safe_dump(payload, sort_keys=False, allow_unicode=True), encoding="utf-8")
    return p


def _merge_config_dicts(base: dict, override: dict) -> dict:
    from config_validation import merge_config_dicts

    return merge_config_dicts(base, override)


def _override_paths_with_organism(configfiles, organism, tmp_dir: Path) -> list[str]:
    """Return configfile override paths, appending a temporary organism override."""
    paths = [str(p) for p in (configfiles or [])]
    if organism:
        override_path = Path(tmp_dir) / "organism_override.yaml"
        _write_yaml(override_path, {"organism": str(organism)})
        paths.append(str(override_path))
    return paths


def _load_merged_config(base_path, override_paths) -> dict:
    cfg = _load_yaml_mapping(base_path)
    for raw in override_paths or []:
        op = Path(raw)
        if not op.is_absolute():
            op = Path.cwd() / op
        if not op.is_file():
            raise ValueError(f"override config not found: {raw}")
        cfg = _merge_config_dicts(cfg, _load_yaml_mapping(op))
    return cfg


def _project_root_for_config(config_path: Path) -> Path:
    """Mirror check_results.py root inference from a config path."""
    cfg_abs = Path(config_path).resolve()
    for candidate in (cfg_abs.parent.parent, cfg_abs.parent):
        if (candidate / "workflow" / "organisms.yaml").is_file() or (
            candidate / "config" / "organisms.yaml"
        ).is_file():
            return candidate
    if cfg_abs.parent.name == "config":
        return cfg_abs.parent.parent
    return cfg_abs.parent


def _resolve_results_dir_from_config(config_path: Path, cfg: dict) -> Path:
    rdir = Path(str(cfg.get("results_dir", "results") or "results"))
    if rdir.is_absolute():
        return rdir
    cfg_abs = Path(config_path).resolve()
    candidates = []
    if cfg_abs.parent.name == "config":
        candidates.append(cfg_abs.parent.parent / rdir)
    candidates.append(cfg_abs.parent / rdir)
    candidates.append(Path.cwd() / rdir)
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def _read_json_dict(path: Path) -> dict:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ValueError(f"cannot read JSON {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a JSON object")
    return data


def _json_print(payload) -> None:
    print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))
