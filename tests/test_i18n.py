"""Localization catalog and rendering smoke tests (issue #50)."""

from __future__ import annotations

import copy
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import config_validation  # noqa: E402
import i18n  # noqa: E402
from report_params import (  # noqa: E402
    load_report_params,
    write_model_report_params,
    write_summary_report_params,
)

CYR = re.compile(r"[\u0400-\u04FF\u0401\u0451]")


class LocaleCatalogTests(unittest.TestCase):
    def test_catalogs_are_complete_and_english_is_default(self):
        versions = i18n.validate_catalogs()
        self.assertEqual(i18n.DEFAULT_LOCALE, "en")
        self.assertIn("ru", i18n.SUPPORTED_LOCALES)
        self.assertEqual(versions["en"], versions["ru"])
        en = i18n.catalog_messages("en")
        ru = i18n.catalog_messages("ru")
        self.assertEqual(set(en), set(ru))
        self.assertGreater(len(en), 500)
        for key, text in en.items():
            self.assertTrue(text.strip(), key)
            self.assertIsNone(CYR.search(text), f"en message contains Cyrillic: {key}")
        self.assertGreater(sum(1 for text in ru.values() if CYR.search(text)), 100)
        self.assertIn("Обзор", ru.values())

    def test_locale_resolution_precedence_and_validation(self):
        self.assertEqual(i18n.resolve_locale(), "en")
        self.assertEqual(i18n.resolve_locale(None, "ru"), "ru")
        self.assertEqual(i18n.resolve_locale({"ui": {"locale": "ru"}}), "ru")
        self.assertEqual(i18n.resolve_locale({"reports": {"locale": "ru"}}), "ru")
        self.assertEqual(i18n.resolve_locale({"locale": "ru"}), "ru")
        self.assertEqual(
            i18n.resolve_locale({"ui": {"locale": "en"}, "locale": "ru"}, "ru-RU"),
            "ru",
        )
        self.assertEqual(i18n.normalize_locale("ru_RU"), "ru")
        self.assertEqual(i18n.normalize_locale("en-US"), "en")
        for bad in ("de", "de-DE", "русский", "ru-", "12"):
            if bad == "":
                self.assertEqual(i18n.normalize_locale(bad), "en")
                continue
            with self.assertRaises(ValueError):
                i18n.normalize_locale(bad)
            with self.assertRaises(ValueError):
                i18n.resolve_locale({}, bad)

    def test_metadata_and_placeholders(self):
        meta = i18n.locale_metadata("ru")
        self.assertEqual(meta["locale"], "ru")
        self.assertEqual(meta["locale_version"], i18n.catalog_version("ru"))
        self.assertEqual(meta["locale_catalog"], "workflow/scripts/locales/ru.json")
        rendered = i18n.localize_placeholders(
            "__T_gl.search__|__TJ_gl.search__|__TC_gl.search__|__LOCALE__|__LOCALE_VERSION__",
            "ru",
        )
        parts = rendered.split("|")
        self.assertIn("Поиск генов", parts[0])
        self.assertIn("Поиск генов", parts[1])
        self.assertIn("Поиск генов", parts[2])
        self.assertEqual(parts[3], "ru")
        self.assertEqual(parts[4], i18n.catalog_version("ru"))
        self.assertEqual(i18n.has_unresolved_placeholders("__T_unknown__"), ["__T_unknown__"])
        with self.assertRaises(KeyError):
            i18n.t("en", "missing.key")
        # HTML/JS escaping is explicit for placeholder values.
        escaped = i18n.localize_placeholders("__T_gl.search__", "en")
        self.assertEqual(escaped, "Search genes")

    def test_number_and_date_formatting_is_locale_safe(self):
        self.assertEqual(i18n.format_number(1234.5, "en"), "1,234.5")
        self.assertEqual(i18n.format_number(1234.5, "ru"), "1\u00a0234,5")
        self.assertEqual(i18n.format_number(-1234.5, "ru"), "-1\u00a0234,5")
        self.assertEqual(i18n.format_number(0.05, "en"), "0.05")
        self.assertEqual(i18n.format_number(0.05, "ru"), "0,05")
        self.assertEqual(i18n.format_number(None, "ru"), "NA")
        self.assertEqual(i18n.format_number(float("nan"), "en"), "NA")
        self.assertEqual(i18n.format_int(1234, "en"), "1,234")
        self.assertEqual(i18n.format_int(1234, "ru"), "1\u00a0234")
        self.assertEqual(i18n.format_percent(0.5, "en"), "50.0%")
        self.assertEqual(i18n.format_percent(0.5, "ru"), "50,0%")
        self.assertEqual(i18n.format_date("2026-12-30T12:34:56Z", "en"), "2026-12-30")
        self.assertEqual(i18n.format_date("2026-12-30T12:34:56Z", "ru"), "30.12.2026")
        self.assertEqual(
            i18n.format_datetime("2026-12-30T12:34:56Z", "en"),
            "2026-12-30 12:34:56 UTC",
        )
        self.assertEqual(
            i18n.format_datetime("2026-12-30T12:34:56Z", "ru"),
            "30.12.2026 12:34:56 UTC",
        )

    def test_config_schema_and_fallback_validation_support_locale(self):
        base = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        schema_props = base["properties"]
        self.assertIn("locale", schema_props)
        self.assertIn("locale", schema_props["ui"]["properties"])
        self.assertIn("locale", schema_props["reports"]["properties"])
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        config_validation.validate_schema(cfg, ROOT)
        for patch in (
            {"locale": "ru"},
            {"ui": {"locale": "ru"}},
            {"reports": {"locale": "en"}},
        ):
            candidate = copy.deepcopy(cfg)
            candidate.update(patch)
            config_validation.validate_schema(candidate, ROOT)
        with self.assertRaises(ValueError):
            bad = copy.deepcopy(cfg)
            bad["locale"] = "de"
            config_validation.validate_schema(bad, ROOT)
        self.assertEqual(config_validation._validate_locale_config({"ui": {"locale": "ru"}}), [])
        self.assertTrue(config_validation._validate_locale_config({"reports": {"locale": "de"}}))

    def test_report_params_record_locale_metadata(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "model_params.json"
            write_model_report_params(
                out,
                root=str(tmp),
                results_dir="results",
                slug="m1_vs_m2",
                model="Model 1",
                organism="human (hsa)",
                manifests={"modern": "results/models/m1_vs_m2/modern/modern_de.manifest.json"},
                locale="ru",
            )
            payload = load_report_params(out, kind="model")
            self.assertEqual(payload["locale"], "ru")
            self.assertEqual(payload["locale_version"], i18n.catalog_version("ru"))
            self.assertEqual(payload["locale_catalog"], "workflow/scripts/locales/ru.json")
            self.assertEqual(payload["localization"]["locale"], "ru")

            summary = tmp / "summary_params.json"
            write_summary_report_params(
                summary,
                root=str(tmp),
                results_dir="results",
                models=[{"name": "Model 1", "slug": "m1"}],
                manifests={"m1": {"modern": "results/models/m1/modern/modern_de.manifest.json"}},
            )
            spayload = load_report_params(summary, kind="summary")
            self.assertEqual(spayload["locale"], "en")
            self.assertEqual(spayload["locale_version"], i18n.catalog_version("en"))


class ReportRenderingLocaleTests(unittest.TestCase):
    def test_dashboard_offline_en_and_ru_smoke(self):
        from dashboard import write_dashboard
        from test_dashboard import rich_fixture

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fixture_tmp, cfg, plan = rich_fixture(tmp)
            outputs = {}
            for loc in ("en", "ru"):
                out_dir = fixture_tmp / "results" / f"dashboard_{loc}"
                res = write_dashboard(
                    out_dir / "dashboard.manifest.json",
                    root=fixture_tmp,
                    results_dir="results",
                    plan=plan,
                    options=cfg["dashboard"],
                    created="2026-01-01T00:00:00Z",
                    locale=loc,
                )
                html = Path(res["html_path"]).read_text(encoding="utf-8")
                data = json.loads(Path(res["data_path"]).read_text(encoding="utf-8"))
                outputs[loc] = (res, html, data)
            en_res, en_html, en_data = outputs["en"]
            ru_res, ru_html, ru_data = outputs["ru"]
            self.assertIn('<html lang="en">', en_html)
            self.assertIn('<html lang="ru">', ru_html)
            self.assertIn('<meta name="rtrans-locale" content="en">', en_html)
            self.assertIn('<meta name="rtrans-locale" content="ru">', ru_html)
            self.assertIsNone(CYR.search(en_html))
            self.assertIsNotNone(CYR.search(ru_html))
            self.assertIn("Обзор", ru_html)
            self.assertIn("Ошибка интерактивного режима", ru_html)
            # Self-contained offline: no network/CDN resources, no unresolved placeholders.
            self.assertNotIn("__T_", en_html)
            self.assertNotIn("__T_", ru_html)
            self.assertNotIn("__LOCALE__", en_html)
            self.assertNotIn("__LOCALE__", ru_html)
            self.assertNotIn('<script src="http', en_html)
            self.assertNotIn('<link rel="stylesheet" href="http', en_html)
            self.assertNotIn("://cdn", en_html.lower())
            # Manifest/locale metadata recorded in both locales.
            for loc, res, data in (("en", en_res, en_data), ("ru", ru_res, ru_data)):
                manifest = res["manifest"]
                self.assertEqual(manifest["locale"], loc)
                self.assertEqual(manifest["locale_version"], i18n.catalog_version(loc))
                self.assertEqual(manifest["locale_catalog"], f"workflow/scripts/locales/{loc}.json")
                self.assertEqual(data["locale"], loc)
                self.assertEqual(data["localization"]["locale"], loc)
            # Analytical content/counters are unchanged between locales.
            self.assertEqual(en_res["manifest"]["n_models"], ru_res["manifest"]["n_models"])
            self.assertEqual(en_res["manifest"]["n_tables"], ru_res["manifest"]["n_tables"])
            self.assertEqual(
                en_res["manifest"]["n_inferential"], ru_res["manifest"]["n_inferential"]
            )
            self.assertEqual(
                en_res["manifest"]["n_descriptive"], ru_res["manifest"]["n_descriptive"]
            )
            self.assertEqual(
                en_res["manifest"]["model_statuses"], ru_res["manifest"]["model_statuses"]
            )
            self.assertEqual(en_data["overview"]["status"], ru_data["overview"]["status"])
            self.assertEqual(en_data["gene_search"]["n_genes"], ru_data["gene_search"]["n_genes"])
            self.assertEqual(sorted(en_data["tables"]), sorted(ru_data["tables"]))
            for tid, table in en_data["tables"].items():
                self.assertEqual(table["total_rows"], ru_data["tables"][tid]["total_rows"])
                self.assertEqual(table["shown_rows"], ru_data["tables"][tid]["shown_rows"])
            for tid, table in en_data["tables"].items():
                other = ru_data["tables"][tid]
                for field in (
                    "columns",
                    "rows",
                    "total_rows",
                    "shown_rows",
                    "truncated",
                    "status",
                    "status_detail",
                ):
                    self.assertEqual(table.get(field), other.get(field), f"{tid}.{field}")

    def test_overview_offline_en_and_ru_smoke(self):
        from overview import generate_overview
        from test_overview import make_fixture

        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(td)
            outputs = {}
            for loc in ("en", "ru"):
                out_dir = fx["root"] / "results" / f"overview_{loc}"
                html_path = fx["root"] / "results" / f"index_{loc}.html"
                manifest, payload = generate_overview(
                    fx["root"],
                    results_dir="results",
                    out_dir=out_dir,
                    html_path=html_path,
                    config={"ui": {"locale": loc}},
                    created="2026-01-01T00:00:00Z",
                )
                html = Path(html_path).read_text(encoding="utf-8")
                outputs[loc] = (manifest, payload, html)
            en_m, en_p, en_html = outputs["en"]
            ru_m, ru_p, ru_html = outputs["ru"]
            self.assertIn('<html lang="en">', en_html)
            self.assertIn('<html lang="ru">', ru_html)
            self.assertIn('<meta name="rtrans-locale" content="en">', en_html)
            self.assertIn('<meta name="rtrans-locale" content="ru">', ru_html)
            self.assertIsNone(CYR.search(en_html))
            self.assertIsNotNone(CYR.search(ru_html))
            self.assertIn("Обзор", ru_html)
            self.assertNotIn("__T_", en_html)
            self.assertNotIn("__T_", ru_html)
            self.assertNotIn("__LOCALE__", en_html)
            self.assertNotIn("__LOCALE__", ru_html)
            for loc, manifest, payload in (("en", en_m, en_p), ("ru", ru_m, ru_p)):
                self.assertEqual(manifest["locale"], loc)
                self.assertEqual(manifest["locale_version"], i18n.catalog_version(loc))
                self.assertEqual(manifest["localization"]["locale"], loc)
                self.assertEqual(payload["locale"], loc)
            self.assertEqual(en_m["n_models"], ru_m["n_models"])
            self.assertEqual(en_m["n_findings"], ru_m["n_findings"])
            self.assertEqual(en_m["status"], ru_m["status"])
            self.assertEqual(
                [f["subject_id"] for f in en_p["findings"]],
                [f["subject_id"] for f in ru_p["findings"]],
            )
            self.assertEqual(
                [f["type"] for f in en_p["findings"]],
                [f["type"] for f in ru_p["findings"]],
            )

    def test_gene_lookup_en_and_ru_smoke(self):
        import gene_lookup as gl
        from test_gene_lookup import make_fixture

        with tempfile.TemporaryDirectory() as td:
            fx = make_fixture(Path(td))
            outputs = {}
            for loc in ("en", "ru"):
                out = fx["root"] / "results" / f"gene_lookup_{loc}"
                manifest, data = gl.generate_gene_lookup(
                    root=fx["root"],
                    results_dir=fx["root"] / "results",
                    out_dir=out,
                    config={"models": fx["models"], "ui": {"locale": loc}},
                    organism=fx["organism"],
                    models=fx["models"],
                    max_static_table_rows=50,
                    locale=loc,
                )
                html = (out / "gene_lookup.html").read_text(encoding="utf-8")
                outputs[loc] = (manifest, data, html)
            en_m, en_d, en_html = outputs["en"]
            ru_m, ru_d, ru_html = outputs["ru"]
            self.assertIn('<html lang="en">', en_html)
            self.assertIn('<html lang="ru">', ru_html)
            self.assertIn('<meta name="rtrans-locale" content="en">', en_html)
            self.assertIn('<meta name="rtrans-locale" content="ru">', ru_html)
            self.assertIsNone(CYR.search(en_html))
            self.assertIsNotNone(CYR.search(ru_html))
            self.assertIn("Карточка гена", ru_html)
            self.assertNotIn("__T_", en_html)
            self.assertNotIn("__LOCALE__", ru_html)
            self.assertEqual(en_m["locale"], "en")
            self.assertEqual(ru_m["locale"], "ru")
            self.assertEqual(ru_m["locale_version"], i18n.catalog_version("ru"))
            self.assertEqual(ru_m["locale_catalog"], "workflow/scripts/locales/ru.json")
            self.assertEqual(en_m["n_genes"], ru_m["n_genes"])
            self.assertEqual(en_m["n_models"], ru_m["n_models"])
            self.assertEqual(en_m["n_genes_with_any_de"], ru_m["n_genes_with_any_de"])
            self.assertEqual(en_d["genes"], ru_d["genes"])


if __name__ == "__main__":
    unittest.main()
