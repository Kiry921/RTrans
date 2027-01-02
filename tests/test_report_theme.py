"""Shared visual theme wiring for Quarto model/summary reports."""

from __future__ import annotations

import json
import re
import sys
import unittest

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import i18n  # noqa: E402

CYR = re.compile(r"[\u0400-\u04FF\u0401\u0451]")


class ReportThemeTests(unittest.TestCase):
    def test_theme_assets_exist_and_stay_offline(self):
        css = (ROOT / "reports" / "rtrans-report.css").read_text(encoding="utf-8")
        js = (ROOT / "reports" / "rtrans-report.js").read_text(encoding="utf-8")
        self.assertGreater(len(css), 2000)
        self.assertGreater(len(js), 2000)
        for text in (css, js):
            self.assertNotIn("http://", text)
            self.assertNotIn("https://", text)
            self.assertNotIn("//cdn", text.lower())
        for needle in (
            "#title-block-header",
            ".rt-kpi-grid",
            ".rt-jump-nav",
            ".rt-table-toolbar",
            ".rt-lightbox",
        ):
            self.assertIn(needle, css, needle)
        for needle in (
            "initHero",
            "initJumpNav",
            "enhanceTables",
            "initLightbox",
            "downloadCsv",
            "rt-table-search",
        ):
            self.assertIn(needle, js, needle)

    def test_qmd_templates_include_theme_and_report_context(self):
        for rel in ("reports/summary_report.qmd", "reports/model_report.qmd"):
            text = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("rtrans-report.css", text, rel)
            self.assertIn("rtrans-report.js", text, rel)
            self.assertIn('id="rtrans-report-context"', text, rel)
            self.assertIn('id="rtrans-report-i18n"', text, rel)
            self.assertIn("report.theme.summary", text, rel)
            self.assertIn("report.theme.filter_placeholder", text, rel)
            self.assertIn("data-report-kind", text, rel)
            self.assertIn("report-theme-style", text, rel)
            self.assertIn("report-theme-script", text, rel)

    def test_reports_rules_track_theme_assets(self):
        text = (ROOT / "workflow" / "rules" / "reports.smk").read_text(encoding="utf-8")
        self.assertGreaterEqual(text.count("rtrans-report.css"), 2)
        self.assertGreaterEqual(text.count("rtrans-report.js"), 2)

    def test_report_theme_localization_keys_complete(self):
        en = json.loads(
            (ROOT / "workflow" / "scripts" / "locales" / "en.json").read_text(encoding="utf-8")
        )
        ru = json.loads(
            (ROOT / "workflow" / "scripts" / "locales" / "ru.json").read_text(encoding="utf-8")
        )
        self.assertEqual(set(en["messages"]), set(ru["messages"]))
        keys = [k for k in en["messages"] if k.startswith("report.theme.")]
        self.assertGreaterEqual(len(keys), 15)
        for key in keys:
            self.assertTrue(en["messages"][key].strip(), key)
            self.assertTrue(ru["messages"][key].strip(), key)
            self.assertIsNone(CYR.search(en["messages"][key]), key)
            # Guard against ASCII '?' corruption of punctuation and translations.
            self.assertNotIn("?", en["messages"][key], key)
            self.assertNotIn("?", ru["messages"][key], key)
            if key != "report.theme.slug":
                self.assertIsNotNone(CYR.search(ru["messages"][key]), key)
        versions = i18n.validate_catalogs()
        self.assertEqual(versions["en"], versions["ru"])


if __name__ == "__main__":
    unittest.main()
