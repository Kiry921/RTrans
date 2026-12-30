"""Central locale/catalog mechanism for RTrans UI and report strings (#50).

English (``en``) is the default locale; Russian (``ru``) is available as a
selectable translation.  Catalogs live in ``workflow/scripts/locales/*.json``
and are shared by Python report generators (and read by the R helper defined
in ``workflow/scripts/i18n.R``).  Message keys are stable identifiers; every
supported catalog must contain the same key set as the English catalog.

Locale selection order (first defined wins):
  1. explicit ``locale=`` / ``--locale`` argument,
  2. ``ui.locale`` in the configuration,
  3. ``reports.locale`` in the configuration,
  4. top-level ``locale`` in the configuration,
  5. :data:`DEFAULT_LOCALE` (``en``).

Invalid locale values raise ``ValueError`` rather than silently falling back.
Generated reports record ``locale``, ``locale_version`` and ``locale_catalog``
in their manifests/metadata so a report's language is always reproducible.
"""

from __future__ import annotations

import contextlib
import contextvars
import html
import json
import math
import re
from datetime import date, datetime, timezone
from pathlib import Path

DEFAULT_LOCALE = "en"
SUPPORTED_LOCALES = ("en", "ru")
CATALOG_DIR = Path(__file__).resolve().parent / "locales"
CATALOG_FILES = {"en": "en.json", "ru": "ru.json"}
CATALOG_REL_PREFIX = "workflow/scripts/locales"

_LOCALE_RE = re.compile(r"^[A-Za-z]{2,8}(?:[-_][A-Za-z0-9]{1,8})*$")
_TOKEN_RE = re.compile(r"__(T|TJ|TC)_([A-Za-z0-9_.-]+)__")
_CURRENT_LOCALE: contextvars.ContextVar[str] = contextvars.ContextVar(
    "rtrans_locale", default=DEFAULT_LOCALE
)
_CATALOG_CACHE: dict[str, dict] = {}


def normalize_locale(value=None, *, allow_none: bool = True) -> str:
    """Return a supported base locale code (``en``/``ru``).

    Accepts BCP-47-like forms such as ``en-US`` or ``ru_RU``.  ``None`` or an
    empty string resolves to :data:`DEFAULT_LOCALE` when ``allow_none`` is
    true; explicit unsupported values always raise ``ValueError``.
    """
    if value is None:
        if allow_none:
            return DEFAULT_LOCALE
        raise ValueError("locale must be one of: " + ", ".join(SUPPORTED_LOCALES))
    if isinstance(value, bool):
        raise ValueError(f"invalid locale value: {value!r}")
    text = str(value).strip()
    if not text:
        if allow_none:
            return DEFAULT_LOCALE
        raise ValueError("locale must be one of: " + ", ".join(SUPPORTED_LOCALES))
    if not _LOCALE_RE.match(text):
        raise ValueError(f"invalid locale {value!r}; supported: {', '.join(SUPPORTED_LOCALES)}")
    base = text.replace("_", "-").split("-")[0].lower()
    if base not in SUPPORTED_LOCALES:
        raise ValueError(f"unsupported locale {value!r}; supported: {', '.join(SUPPORTED_LOCALES)}")
    return base


def _config_locale_value(config) -> str | None:
    if not isinstance(config, dict):
        return None
    for section_key in ("ui", "reports"):
        section = config.get(section_key)
        if isinstance(section, dict) and "locale" in section:
            return section.get("locale")
    if "locale" in config:
        return config.get("locale")
    return None


def resolve_locale(config=None, explicit=None) -> str:
    """Resolve the effective locale from an explicit value and/or config."""
    if explicit is not None:
        return normalize_locale(explicit)
    value = _config_locale_value(config)
    if value is not None:
        return normalize_locale(value)
    return DEFAULT_LOCALE


def current_locale() -> str:
    """Return the locale active in the current context (default ``en``)."""
    return normalize_locale(_CURRENT_LOCALE.get())


@contextlib.contextmanager
def locale_context(locale):
    """Temporarily set the active locale for R()/tr() lookups."""
    resolved = normalize_locale(locale)
    token = _CURRENT_LOCALE.set(resolved)
    try:
        yield resolved
    finally:
        _CURRENT_LOCALE.reset(token)


def catalog_path(locale=None) -> Path:
    loc = normalize_locale(locale)
    return CATALOG_DIR / CATALOG_FILES[loc]


def catalog_relpath(locale=None) -> str:
    loc = normalize_locale(locale)
    return f"{CATALOG_REL_PREFIX}/{CATALOG_FILES[loc]}"


def load_catalog(locale=None) -> dict:
    """Load and cache a locale catalog JSON object."""
    loc = normalize_locale(locale)
    if loc in _CATALOG_CACHE:
        return _CATALOG_CACHE[loc]
    path = catalog_path(loc)
    if not path.is_file():
        raise FileNotFoundError(f"locale catalog is missing: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or not isinstance(data.get("messages"), dict):
        raise ValueError(f"invalid locale catalog format: {path}")
    declared = data.get("locale")
    if declared != loc:
        raise ValueError(f"locale catalog {path} declares locale {declared!r}, expected {loc!r}")
    if not str(data.get("version") or "").strip():
        raise ValueError(f"locale catalog {path} must define a non-empty version")
    messages = data["messages"]
    for key, value in messages.items():
        if not isinstance(key, str) or not isinstance(value, str):
            raise ValueError(f"locale catalog {path}: messages must map strings to strings")
    _CATALOG_CACHE[loc] = data
    return data


def clear_cache() -> None:
    _CATALOG_CACHE.clear()


def catalog_version(locale=None) -> str:
    return str(load_catalog(locale)["version"])


def catalog_messages(locale=None) -> dict[str, str]:
    return dict(load_catalog(locale)["messages"])


def catalog_keys(locale=None) -> set[str]:
    return set(catalog_messages(locale))


def validate_catalogs() -> None:
    """Raise ``ValueError`` if catalogs are incomplete or inconsistent."""
    versions = {}
    key_sets = {}
    for loc in SUPPORTED_LOCALES:
        data = load_catalog(loc)
        versions[loc] = str(data["version"])
        keys = set(data["messages"].keys())
        if not keys:
            raise ValueError(f"locale catalog {loc!r} has no messages")
        for key in keys:
            if not key or not re.match(r"^[A-Za-z0-9_.-]+$", key):
                raise ValueError(f"locale catalog {loc!r}: invalid message key {key!r}")
        key_sets[loc] = keys
    english = key_sets[DEFAULT_LOCALE]
    for loc in SUPPORTED_LOCALES:
        missing = sorted(english - key_sets[loc])
        extra = sorted(key_sets[loc] - english)
        if missing:
            raise ValueError(f"locale {loc!r} misses catalog keys: {', '.join(missing[:10])}")
        if extra:
            raise ValueError(f"locale {loc!r} has keys absent from en: {', '.join(extra[:10])}")
    return versions


def t(locale, key: str, **params) -> str:
    """Translate ``key`` for ``locale`` (falling back to English if needed)."""
    loc = normalize_locale(locale)
    catalog = load_catalog(loc)
    messages = catalog["messages"]
    if key in messages:
        text = messages[key]
    else:
        english = load_catalog(DEFAULT_LOCALE)["messages"]
        if key not in english:
            raise KeyError(f"unknown localization key: {key!r}")
        text = english[key]
    if params:
        try:
            text = text.format(**params)
        except (KeyError, IndexError, ValueError) as exc:
            raise ValueError(
                f"cannot format localization key {key!r} for locale {loc!r}: {exc}"
            ) from exc
    return text


def R(key: str, **params) -> str:
    """Translate ``key`` using the active context locale."""
    return t(current_locale(), key, **params)


def locale_metadata(locale=None, *, source: str | None = None) -> dict:
    """Return the metadata block recorded in report manifests/params."""
    loc = normalize_locale(locale)
    meta = {
        "locale": loc,
        "locale_version": catalog_version(loc),
        "locale_catalog": catalog_relpath(loc),
    }
    if source is not None:
        meta["locale_source"] = source
    return meta


def localize_placeholders(text: str, locale=None, *, extra: dict | None = None) -> str:
    """Render template placeholders ``__T_key__``/``__TJ_key__``/``__TC_key__``.

    ``__T_key__`` is replaced by HTML-escaped text, ``__TJ_key__`` by a
    JavaScript string-safe fragment (without surrounding quotes), ``__TC_key__``
    by plain text (for JS comments), and ``__LOCALE__``/``__LOCALE_VERSION__``
    by the resolved locale metadata.
    """
    loc = normalize_locale(locale)

    def repl(match: re.Match) -> str:
        kind = match.group(1)
        key = match.group(2)
        value = t(loc, key)
        if extra and key in extra:
            value = str(extra[key])
        if kind == "T":
            return html.escape(value, quote=True)
        if kind == "TC":
            return value.replace("\r", " ").replace("\n", " ")
        # JS string content (without quotes)
        escaped = json.dumps(value, ensure_ascii=False)[1:-1]
        return escaped.replace("</", "<\\/")

    rendered = _TOKEN_RE.sub(repl, text)
    rendered = rendered.replace("__LOCALE_VERSION__", catalog_version(loc))
    rendered = rendered.replace("__LOCALE__", loc)
    return rendered


def has_unresolved_placeholders(text: str) -> list[str]:
    return sorted(set(m.group(0) for m in _TOKEN_RE.finditer(text)))


# ---------------------------------------------------------------------------
# Locale-safe number/date formatting (display only; machine data stay raw)
# ---------------------------------------------------------------------------
_LOCALE_FORMATS = {
    "en": {"decimal": ".", "group": ",", "date_order": "ymd", "date_sep": "-"},
    "ru": {"decimal": ",", "group": "\u00a0", "date_order": "dmy", "date_sep": "."},
}


def _group_digits(digits: str, sep: str) -> str:
    if len(digits) <= 3:
        return digits
    chunks = []
    while digits:
        chunks.append(digits[-3:])
        digits = digits[:-3]
    return sep.join(reversed(chunks))


def format_number(value, locale=None, *, decimals: int | None = None, grouping: bool = True) -> str:
    """Format a number for display in a locale-safe deterministic way.

    English uses ``1,234.5``; Russian uses non-breaking-space grouping and a
    decimal comma (``1\u00a0234,5``).  Missing/non-finite values return
    ``"NA"`` explicitly (never zero).  Machine-readable JSON/TSV payloads must
    keep raw numeric values instead of calling this helper.
    """
    loc = normalize_locale(locale)
    if value is None:
        return "NA"
    try:
        num = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(num):
        return "NA"
    if decimals is not None:
        if isinstance(decimals, bool) or not isinstance(decimals, int) or decimals < 0:
            raise ValueError("decimals must be a non-negative integer or None")
        if abs(num) < 10**15:
            s = f"{num:.{decimals}f}"
        else:
            s = f"{num:.{decimals}e}"
    else:
        if num == 0:
            s = "0"
        elif num.is_integer() and abs(num) < 1e15:
            s = str(int(num))
        else:
            s = f"{num:.12g}"
    sign = ""
    if s.startswith("-"):
        sign, s = "-", s[1:]
    exp = ""
    if "e" in s or "E" in s:
        idx = min(i for i in (s.find("e"), s.find("E")) if i != -1)
        s, exp = s[:idx], s[idx:]
    if "." in s:
        int_part, frac = s.split(".", 1)
    else:
        int_part, frac = s, ""
    fmt = _LOCALE_FORMATS[loc]
    if grouping and len(int_part) > 3 and int_part.isdigit():
        int_part = _group_digits(int_part, fmt["group"])
    out = int_part + (fmt["decimal"] + frac if frac else "")
    return sign + out + exp


def format_int(value, locale=None, *, grouping: bool = True) -> str:
    if value is None:
        return "NA"
    try:
        num = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(num) or not num.is_integer():
        return format_number(value, locale, grouping=grouping)
    return format_number(int(num), locale, grouping=grouping)


def format_date(value, locale=None) -> str:
    """Format a date as an unambiguous locale-specific calendar date."""
    if value is None:
        return "NA"
    loc = normalize_locale(locale)
    if isinstance(value, datetime):
        d = value.date()
    elif isinstance(value, date):
        d = value
    else:
        text = str(value).strip()
        if not text:
            return "NA"
        try:
            parsed = datetime.fromisoformat(text.replace("Z", "+00:00"))
            d = parsed.date()
        except ValueError:
            try:
                d = date.fromisoformat(text[:10])
            except ValueError:
                return text
    fmt = _LOCALE_FORMATS[loc]
    y, m, day = f"{d.year:04d}", f"{d.month:02d}", f"{d.day:02d}"
    if fmt["date_order"] == "dmy":
        return fmt["date_sep"].join((day, m, y))
    return fmt["date_sep"].join((y, m, day))


def format_datetime(value, locale=None, *, timezone_label: str = "UTC") -> str:
    """Format an ISO/date-time value deterministically for ``locale``."""
    if value is None:
        return "NA"
    loc = normalize_locale(locale)
    dt = None
    if isinstance(value, datetime):
        dt = value
    else:
        text = str(value).strip()
        if not text:
            return "NA"
        try:
            dt = datetime.fromisoformat(text.replace("Z", "+00:00"))
        except ValueError:
            return text
    if dt.tzinfo is not None:
        dt = dt.astimezone(timezone.utc)
    date_part = format_date(dt.date(), loc)
    time_part = dt.strftime("%H:%M:%S")
    suffix = f" {timezone_label}" if dt.tzinfo is not None else ""
    return f"{date_part} {time_part}{suffix}"


def format_percent(value, locale=None, *, decimals: int = 1) -> str:
    """Format a 0..1 fraction as a locale-specific percentage."""
    if value is None:
        return "NA"
    try:
        num = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(num):
        return "NA"
    loc = normalize_locale(locale)
    return f"{format_number(num * 100.0, loc, decimals=decimals)}%"


__all__ = [
    "CATALOG_DIR",
    "DEFAULT_LOCALE",
    "SUPPORTED_LOCALES",
    "R",
    "catalog_keys",
    "catalog_messages",
    "catalog_path",
    "catalog_relpath",
    "catalog_version",
    "clear_cache",
    "current_locale",
    "format_date",
    "format_datetime",
    "format_int",
    "format_number",
    "format_percent",
    "has_unresolved_placeholders",
    "load_catalog",
    "locale_context",
    "locale_metadata",
    "localize_placeholders",
    "normalize_locale",
    "resolve_locale",
    "t",
    "validate_catalogs",
]
