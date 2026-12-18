import json
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from report_params import (  # noqa: E402
    load_report_params,
    validate_model_params,
    validate_summary_params,
    write_model_report_params,
    write_summary_report_params,
)


class ReportParamsTests(unittest.TestCase):
    def test_model_roundtrip_unicode_and_long_paths(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td) / "папка с пробелами" / ("длинный_" + "x" * 80)
            out = tmp / "report_params.json"
            root = str(Path(td) / "проект с пробелами")
            written = write_model_report_params(
                out,
                root=root,
                results_dir="результаты/experiment 1",
                slug="m1_vs_m2",
                model="Модель 1 vs Model 2 (ü)",
                organism="Arabidopsis thaliana (ath)",
                manifests={
                    "modern": "результаты/experiment 1/models/m1_vs_m2/modern/modern_de.manifest.json",
                    "de": "результаты/experiment 1/models/m1_vs_m2/de/de.manifest.json",
                },
            )
            self.assertEqual(Path(written), out)
            payload = load_report_params(out, kind="model")
            self.assertEqual(payload["schema_version"], 1)
            self.assertEqual(payload["slug"], "m1_vs_m2")
            self.assertEqual(payload["model"], "Модель 1 vs Model 2 (ü)")
            self.assertEqual(set(payload["manifests"]), {"modern", "de"})

    def test_hundreds_of_models_and_long_paths(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "summary_report_params.json"
            models = [
                {"name": f"Модель {i} — сравнение (ε)", "slug": f"model_{i:03d}"}
                for i in range(300)
            ]
            long_prefix = "results/" + "/".join(["segment_" + "y" * 40] * 5) + "/"
            manifests = {
                m["slug"]: {
                    "modern": f"{long_prefix}models/{m['slug']}/modern/modern_de.manifest.json"
                }
                for m in models
            }
            write_summary_report_params(
                out,
                root=str(Path(td) / "root with spaces"),
                results_dir="results",
                models=models,
                manifests=manifests,
            )
            payload = load_report_params(out, kind="summary")
            self.assertEqual(len(payload["models"]), 300)
            self.assertEqual(len(payload["manifests"]), 300)
            self.assertEqual(payload["models"][299]["slug"], "model_299")
            self.assertGreater(out.stat().st_size, 50000)

    def test_invalid_model_params_rejected(self):
        base = {
            "schema_version": 1,
            "root": "C:/root",
            "results_dir": "results",
            "slug": "slug_1",
            "model": "M",
            "organism": "",
            "manifests": {"modern": "results/models/slug_1/modern/modern_de.manifest.json"},
        }
        validate_model_params(dict(base))
        bad_cases = [
            {**base, "schema_version": 2},
            {**base, "schema_version": True},
            {k: v for k, v in base.items() if k != "root"},
            {**base, "slug": "Bad Slug"},
            {**base, "manifests": {"modern": "results/not_manifest.tsv"}},
            {**base, "manifests": {"bad step": "results/a.manifest.json"}},
            {**base, "manifests": {"modern": "results/a\nb.manifest.json"}},
            {**base, "root": "bad\x00path"},
        ]
        for case in bad_cases:
            with self.subTest(case=case):
                with self.assertRaises(ValueError):
                    validate_model_params(case)

    def test_invalid_summary_params_rejected(self):
        base = {
            "schema_version": 1,
            "root": "C:/root",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
            "manifests": {"m1": {"modern": "results/models/m1/modern/modern_de.manifest.json"}},
        }
        validate_summary_params(dict(base))
        bad_cases = [
            {**base, "models": []},
            {**base, "models": [{"name": "M1", "slug": "m1"}, {"name": "M2", "slug": "m1"}]},
            {**base, "models": [{"name": "", "slug": "m1"}]},
            {**base, "manifests": {}},
            {**base, "manifests": {"other": {"modern": "a.manifest.json"}}},
            {**base, "manifests": {"m1": {"modern": "not-a-manifest.tsv"}}},
            {**base, "results_dir": ""},
        ]
        for case in bad_cases:
            with self.subTest(case=case):
                with self.assertRaises(ValueError):
                    validate_summary_params(case)


if __name__ == "__main__":
    unittest.main()
