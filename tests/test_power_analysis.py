from __future__ import annotations

import hashlib
import json
import math
import platform
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import power_analysis as pa  # noqa: E402

CLI = ROOT / "bin" / "rtrans-power.py"


def _base_raw(**overrides):
    raw = {
        "design": "two_group",
        "baseline_mean": 50.0,
        "dispersion": 0.1,
        "log2fc": 0.7,
        "n_per_group": 8,
        "simulations": 100,
        "seed": 1,
    }
    raw.update(overrides)
    return raw


def _sample_raw(**overrides):
    raw = _base_raw(**overrides)
    raw.pop("n_per_group", None)
    raw.setdefault("mode", "sample_size")
    raw.setdefault("target_power", 0.8)
    return raw


def _run_cli(args, cwd):
    return subprocess.run(
        [sys.executable, str(CLI), *[str(a) for a in args]],
        cwd=str(cwd),
        capture_output=True,
        text=True,
    )


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _write_pilot(tmp: Path, counts_text: str, samples_text: str, *, csv: bool = False):
    suffix = ".csv" if csv else ".tsv"
    counts = _write(tmp / f"pilot_counts{suffix}", counts_text)
    samples = _write(tmp / f"pilot_samples{suffix}", samples_text)
    return counts, samples


def _parse_tsv(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    rows = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
    return header, rows


class NumericalPrimitiveTests(unittest.TestCase):
    def test_t_pvalue_matches_known_reference_constants(self):
        # Critical values of the Student t distribution (independent
        # two-sided 0.05 / one-sided 0.05 reference table values).
        cases = [
            (2.2281388519649385, 10, "two_sided", 0.05),
            (2.2281388519649385, 10, "greater", 0.025),
            (2.2281388519649385, 10, "less", 0.975),
            (-2.2281388519649385, 10, "greater", 0.975),
            (-2.2281388519649385, 10, "less", 0.025),
            (1.8124611228107335, 10, "greater", 0.05),
            (1.8124611228107335, 10, "two_sided", 0.10),
            (12.706204736432095, 1, "two_sided", 0.05),
            (2.0422724563012373, 30, "two_sided", 0.05),
            (0.0, 10, "two_sided", 1.0),
            (0.0, 10, "greater", 0.5),
            (0.0, 10, "less", 0.5),
        ]
        for t_value, df, alternative, expected in cases:
            with self.subTest(t=t_value, df=df, alternative=alternative):
                got = pa.t_pvalue(t_value, df, alternative)
                self.assertAlmostEqual(got, expected, places=8)
        for bad in [
            (float("nan"), 10, "two_sided"),
            (1.0, 0, "two_sided"),
            (1.0, 10, "two-sided"),
        ]:
            with self.subTest(bad=bad), self.assertRaises(pa.PowerAnalysisError):
                pa.t_pvalue(*bad)

    def test_poisson_sampler_matches_analytic_moments(self):
        n_draws = 12000
        for index, lam in enumerate([0.5, 3.0, 9.9, 10.0, 50.0, 500.0]):
            with self.subTest(lam=lam):
                rng = random.Random(1000 + index)
                values = [pa.draw_poisson(rng, lam) for _ in range(n_draws)]
                self.assertTrue(all(isinstance(v, int) and v >= 0 for v in values))
                mean = sum(values) / n_draws
                variance = sum((v - mean) ** 2 for v in values) / n_draws
                mean_tol = 5.0 * math.sqrt(lam / n_draws) + 0.01
                var_tol = 5.0 * math.sqrt((lam + 2.0 * lam * lam) / n_draws) + 0.05
                self.assertLess(abs(mean - lam), mean_tol)
                self.assertLess(abs(variance - lam), var_tol)
        rng = random.Random(1)
        self.assertEqual(pa.draw_poisson(rng, 0.0), 0)
        for bad in [-1.0, float("nan"), float("inf")]:
            with self.assertRaises(pa.PowerAnalysisError):
                pa.draw_poisson(rng, bad)

    def test_nb2_generator_matches_analytic_mean_and_variance(self):
        n_draws = 18000
        cases = [(20.0, 0.2), (5.0, 0.5), (200.0, 0.05), (50.0, 0.0)]
        for index, (mean_param, dispersion) in enumerate(cases):
            with self.subTest(mean=mean_param, dispersion=dispersion):
                rng = random.Random(2000 + index)
                values = [pa.draw_nb2_count(rng, mean_param, dispersion) for _ in range(n_draws)]
                self.assertTrue(all(isinstance(v, int) and v >= 0 for v in values))
                sample_mean = sum(values) / n_draws
                sample_var = sum((v - sample_mean) ** 2 for v in values) / n_draws
                theoretical_var = mean_param + dispersion * mean_param * mean_param
                mean_tol = 5.0 * math.sqrt(theoretical_var / n_draws) + 0.05
                var_tol = 0.18 * theoretical_var + 0.15
                self.assertLess(abs(sample_mean - mean_param), mean_tol)
                self.assertLess(abs(sample_var - theoretical_var), var_tol)
        rng = random.Random(1)
        with self.assertRaises(pa.PowerAnalysisError):
            pa.draw_nb2_count(rng, 10.0, -0.1)


class ParameterResolutionTests(unittest.TestCase):
    def assert_error(self, fragment, raw):
        with self.assertRaises(pa.PowerAnalysisError) as ctx:
            pa.resolve_parameters(raw)
        self.assertIn(fragment, str(ctx.exception))

    def test_missing_dispersion_and_effect_are_explicit_errors(self):
        raw = _base_raw()
        missing_disp = dict(raw)
        missing_disp.pop("dispersion")
        self.assert_error("missing dispersion", missing_disp)
        missing_effect = dict(raw)
        missing_effect.pop("log2fc")
        self.assert_error("missing effect size", missing_effect)
        missing_baseline = dict(raw)
        missing_baseline.pop("baseline_mean")
        self.assert_error("missing baseline_mean", missing_baseline)
        no_mode = dict(raw)
        no_mode.pop("n_per_group")
        self.assert_error("specify n_per_group", no_mode)
        ambiguous = dict(raw, target_power=0.8)
        self.assert_error("ambiguous analysis mode", ambiguous)

    def test_parameter_validation_errors(self):
        cases = [
            ("only one of 'dispersion' or 'bcv'", _base_raw(bcv=0.3)),
            ("unknown parameter(s): bogus", _base_raw(bogus=1)),
            ("alpha must satisfy", _base_raw(alpha=0.0)),
            ("alpha must satisfy", _base_raw(alpha=1.0)),
            ("alpha must be a finite number", _base_raw(alpha=float("nan"))),
            ("alpha must be a finite number", _base_raw(alpha=True)),
            ("simulations must be >= 10", _base_raw(simulations=9)),
            ("simulations must be an integer", _base_raw(simulations=100.0)),
            ("seed must be >= 0", _base_raw(seed=-1)),
            ("n_per_group must be >= 2", _base_raw(n_per_group=1)),
            ("unsupported design", _base_raw(design="three_group")),
            ("unsupported alternative", _base_raw(alternative="both")),
            ("unsupported mode", _base_raw(mode="powerr")),
            ("min_n", _base_raw(mode="power", min_n=2)),
            (
                "min_n, max_n and n_grid are only valid in sample_size mode",
                _base_raw(n_grid=[2, 4]),
            ),
            (
                "ambiguous analysis mode",
                _base_raw(n_per_group=8, target_power=0.8),
            ),
            (
                "max_n (2) must be >= min_n (3)",
                _sample_raw(min_n=3, max_n=2),
            ),
            (
                "supply either n_grid or min_n/max_n, not both",
                _sample_raw(n_grid=[2, 4], min_n=2),
            ),
            (
                "n_grid contains duplicate values",
                _sample_raw(n_grid=[2, 4, 2]),
            ),
            (
                "n_grid entry must be >= 2",
                _sample_raw(n_grid=[2, 1]),
            ),
            (
                "n_per_group is not valid in sample_size mode",
                _base_raw(mode="sample_size", target_power=0.8, n_per_group=5),
            ),
            (
                "dispersion must be a finite number",
                _base_raw(dispersion=float("nan")),
            ),
            (
                "dispersion must be a finite value >= 0",
                _base_raw(dispersion=-0.1),
            ),
            (
                "pilot counts and pilot samples must be supplied together",
                _base_raw(pilot_counts="counts.tsv"),
            ),
        ]
        for fragment, raw in cases:
            with self.subTest(fragment=fragment):
                self.assert_error(fragment, raw)

    def test_group_and_contrast_validation(self):
        two_mapping_no_groups = {
            "design": "two_group",
            "group_means": {"reference": 50, "treatment": 100},
            "dispersion": 0.1,
            "n_per_group": 5,
            "simulations": 10,
        }
        self.assert_error("group_means mapping requires an explicit groups", two_mapping_no_groups)

        with_baseline = dict(
            two_mapping_no_groups, groups=["reference", "treatment"], baseline_mean=50
        )
        self.assert_error("baseline_mean cannot be combined with group_means", with_baseline)

        bad_mean = dict(
            two_mapping_no_groups, groups=["reference", "treatment"], group_means=[50, 0]
        )
        self.assert_error("group_means[1] must be > 0", bad_mean)

        multi_bad_sum = {
            "design": "multi_group",
            "groups": ["a", "b", "c"],
            "group_means": [10, 20, 30],
            "contrast": [-1, 0.5, 1],
            "dispersion": 0.1,
            "n_per_group": 5,
            "simulations": 10,
        }
        self.assert_error("contrast coefficients must sum to zero", multi_bad_sum)

        multi_zero = dict(multi_bad_sum, contrast=[0, 0, 0])
        self.assert_error("must not all be zero", multi_zero)

        multi_missing_contrast = {
            "design": "multi_group",
            "groups": ["a", "b"],
            "group_means": [10, 20],
            "dispersion": 0.1,
            "n_per_group": 5,
            "simulations": 10,
        }
        self.assert_error("multi_group requires an explicit 'contrast'", multi_missing_contrast)

        multi_missing_groups = dict(multi_missing_contrast, groups=None, contrast=[-1, 1])
        self.assert_error("requires an explicit 'groups'", multi_missing_groups)

        multi_bad_keys = dict(multi_missing_contrast, contrast={"a": -1, "b": 1, "c": 0})
        self.assert_error("contrast keys must match groups exactly", multi_bad_keys)

        multi_log2fc = {
            "design": "multi_group",
            "groups": ["a", "b"],
            "contrast": [-1, 1],
            "log2fc": 1.0,
            "dispersion": 0.1,
            "n_per_group": 5,
            "simulations": 10,
        }
        self.assert_error("log2fc is not supported for multi_group", multi_log2fc)

        two_contrast = _base_raw(contrast={"reference": -1, "treatment": 1})
        self.assert_error("contrast is only configurable for multi_group", two_contrast)

        both_effects = _base_raw(group_means=[50, 100])
        self.assert_error("specify only one of 'log2fc' or 'group_means'", both_effects)

    def test_bcv_and_dispersion_are_equivalent(self):
        raw_disp = _base_raw(dispersion=0.09, simulations=100, seed=2)
        raw_bcv = _base_raw(dispersion=None, bcv=0.3, simulations=100, seed=2)
        raw_bcv.pop("dispersion")
        p_disp = pa.resolve_parameters(raw_disp)
        p_bcv = pa.resolve_parameters(raw_bcv)
        self.assertAlmostEqual(p_bcv.dispersion, 0.09, places=12)
        self.assertAlmostEqual(p_bcv.bcv, 0.3, places=12)
        self.assertEqual(p_disp.parameter_sources["dispersion"], "explicit")
        self.assertEqual(p_bcv.parameter_sources["dispersion"], "explicit")
        self.assertEqual(p_bcv.parameter_sources["bcv"], "explicit")
        self.assertEqual(p_disp.dispersion_parameterization, "dispersion")
        self.assertEqual(p_bcv.dispersion_parameterization, "bcv")
        ev_disp = pa.simulate_power(p_disp, 8)
        ev_bcv = pa.simulate_power(p_bcv, 8)
        self.assertEqual(ev_disp["rejections"], ev_bcv["rejections"])
        self.assertEqual(ev_disp["rng_seed"], ev_bcv["rng_seed"])

    def test_defaults_and_parameter_sources(self):
        raw = {
            "design": "two_group",
            "baseline_mean": 50,
            "dispersion": 0.1,
            "log2fc": 1.0,
            "n_per_group": 5,
        }
        params = pa.resolve_parameters(raw, sources={"design": "config", "dispersion": "config"})
        self.assertEqual(params.alpha, 0.05)
        self.assertEqual(params.alternative, "two_sided")
        self.assertEqual(params.simulations, 1000)
        self.assertEqual(params.seed, 1)
        for key in ("alpha", "alternative", "simulations", "seed"):
            self.assertEqual(params.parameter_sources[key], "default")
        self.assertEqual(params.parameter_sources["design"], "config")
        self.assertEqual(params.parameter_sources["dispersion"], "config")
        self.assertEqual(params.parameter_sources["group_means"], "derived")
        self.assertEqual(params.parameter_sources["contrast"], "derived")
        self.assertEqual(params.parameter_sources["mode"], "derived")
        self.assertEqual(params.parameter_sources["bcv"], "derived")
        self.assertEqual(params.parameter_sources["min_n"], "not_applicable")

    def test_group_means_lists_and_mappings_resolve_to_same_contract(self):
        p_list = pa.resolve_parameters(
            {
                "design": "two_group",
                "groups": ["control", "treated"],
                "group_means": [50, 100],
                "dispersion": 0.1,
                "n_per_group": 5,
                "simulations": 10,
            }
        )
        p_map = pa.resolve_parameters(
            {
                "design": "two_group",
                "groups": ["control", "treated"],
                "group_means": {"control": 50, "treated": 100},
                "dispersion": 0.1,
                "n_per_group": 5,
                "simulations": 10,
            }
        )
        self.assertEqual(p_list.group_means, {"control": 50.0, "treated": 100.0})
        self.assertEqual(p_list.group_means, p_map.group_means)
        self.assertEqual(p_list.contrast, {"control": -1.0, "treated": 1.0})
        self.assertEqual(p_list.contrast, p_map.contrast)
        self.assertIsNone(p_list.log2fc)
        self.assertIsNone(p_list.baseline_mean)

        multi_list = pa.resolve_parameters(
            {
                "design": "multi_group",
                "groups": ["a", "b", "c"],
                "group_means": [10, 20, 40],
                "contrast": [-1, 0, 1],
                "dispersion": 0.05,
                "n_per_group": 5,
                "simulations": 10,
            }
        )
        multi_map = pa.resolve_parameters(
            {
                "design": "multi_group",
                "groups": ["a", "b", "c"],
                "group_means": {"a": 10, "b": 20, "c": 40},
                "contrast": {"a": -1, "b": 0, "c": 1},
                "dispersion": 0.05,
                "n_per_group": 5,
                "simulations": 10,
            }
        )
        self.assertEqual(multi_list.group_means, multi_map.group_means)
        self.assertEqual(multi_list.contrast, multi_map.contrast)


class PilotDataTests(unittest.TestCase):
    def _standard_pilot(self, tmp: Path):
        counts_text = "gene_id\ts1\ts2\ts3\ts4\ts5\ts6\ng1\t10\t20\t30\t40\t50\t60\n"
        samples_text = (
            "sample\tgroup\tsubject\n"
            "s1\tcontrol\tsub1\n"
            "s2\tcontrol\tsub2\n"
            "s3\tcontrol\tsub3\n"
            "s4\ttreated\tsub1\n"
            "s5\ttreated\tsub2\n"
            "s6\ttreated\tsub3\n"
        )
        return _write_pilot(tmp, counts_text, samples_text)

    def test_pilot_mom_dispersion_and_baseline_reference_values(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            counts, samples = self._standard_pilot(tmp)
            params = pa.resolve_parameters(
                {
                    "design": "two_group",
                    "log2fc": 1.0,
                    "n_per_group": 5,
                    "simulations": 10,
                    "seed": 2,
                    "pilot_counts": str(counts),
                    "pilot_samples": str(samples),
                    "reference_group": "control",
                }
            )
            # Hand calculation:
            # control mean 20, SS = 200; treated mean 50, SS = 200;
            # numerator = (200 - 2*20) + (200 - 2*50) = 160 + 100 = 260
            # denominator = 2*20^2 + 2*50^2 = 800 + 5000 = 5800
            self.assertAlmostEqual(params.dispersion, 260.0 / 5800.0, places=14)
            self.assertAlmostEqual(params.bcv, math.sqrt(260.0 / 5800.0), places=14)
            self.assertAlmostEqual(params.baseline_mean, 20.0, places=12)
            self.assertEqual(params.parameter_sources["dispersion"], "pilot_mom")
            self.assertEqual(params.parameter_sources["baseline_mean"], "pilot_mom")
            self.assertEqual(params.parameter_sources["log2fc"], "explicit")
            detail = params.pilot_estimation["dispersion"]
            self.assertEqual(detail["method"], "weighted_method_of_moments_NB2_within_group")
            self.assertEqual(detail["numerator"], 260.0)
            self.assertEqual(detail["denominator"], 5800.0)
            self.assertEqual(detail["estimate_raw"], 260.0 / 5800.0)
            self.assertEqual(detail["estimate"], 260.0 / 5800.0)
            self.assertFalse(detail["floored_at_zero"])
            self.assertEqual(detail["within_group_df_per_gene"], 4)
            self.assertEqual(detail["total_within_group_df"], 4)
            self.assertEqual(params.pilot_estimation["used_for"], ["baseline_mean", "dispersion"])
            baseline = params.pilot_estimation["baseline_mean"]
            self.assertEqual(baseline["sum_counts"], 60)
            self.assertEqual(baseline["n_values"], 3)
            self.assertEqual(baseline["estimate"], 20.0)
            roles = {entry["role"]: entry for entry in params.input_files}
            self.assertEqual(set(roles), {"pilot_counts", "pilot_samples"})
            for role, path in (("pilot_counts", counts), ("pilot_samples", samples)):
                self.assertEqual(
                    roles[role]["sha256"], hashlib.sha256(path.read_bytes()).hexdigest()
                )
                self.assertEqual(roles[role]["size"], path.stat().st_size)

    def test_pilot_negative_mom_dispersion_is_floored_and_recorded(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            counts_text = "gene_id\ts1\ts2\ts3\ts4\ts5\ts6\ng1\t10\t11\t10\t10\t11\t10\n"
            samples_text = (
                "sample\tgroup\n"
                "s1\tcontrol\ns2\tcontrol\ns3\tcontrol\n"
                "s4\ttreated\ns5\ttreated\ns6\ttreated\n"
            )
            counts, samples = _write_pilot(tmp, counts_text, samples_text)
            params = pa.resolve_parameters(
                {
                    "design": "two_group",
                    "log2fc": 1.0,
                    "n_per_group": 5,
                    "simulations": 10,
                    "seed": 2,
                    "pilot_counts": str(counts),
                    "pilot_samples": str(samples),
                    "reference_group": "control",
                }
            )
            self.assertEqual(params.dispersion, 0.0)
            self.assertEqual(params.bcv, 0.0)
            detail = params.pilot_estimation["dispersion"]
            self.assertLess(detail["estimate_raw"], 0.0)
            self.assertTrue(detail["floored_at_zero"])
            self.assertEqual(detail["estimate"], 0.0)
            self.assertTrue(any("Poisson boundary" in w for w in params.warnings))
            self.assertEqual(params.parameter_sources["dispersion"], "pilot_mom")

    def test_pilot_csv_and_extra_sample_columns(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            counts_text = "gene_id,s1,s2,s3,s4\ng1,10,20,30,40\ng2,12,18,32,38\n"
            samples_text = (
                "sample,group,batch,note\n"
                "s1,control,b1,ok\n"
                "s2,control,b1,ok\n"
                "s3,treated,b1,ok\n"
                "s4,treated,b1,ok\n"
            )
            counts, samples = _write_pilot(tmp, counts_text, samples_text, csv=True)
            params = pa.resolve_parameters(
                {
                    "design": "two_group",
                    "log2fc": 0.5,
                    "n_per_group": 4,
                    "simulations": 10,
                    "pilot_counts": str(counts),
                    "pilot_samples": str(samples),
                    "reference_group": "control",
                }
            )
            self.assertGreater(params.dispersion, 0.0)
            self.assertAlmostEqual(params.baseline_mean, 15.0)
            self.assertEqual(params.pilot_estimation["used_for"], ["baseline_mean", "dispersion"])

    def test_pilot_validation_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            base_samples = "sample\tgroup\ns1\tcontrol\ns2\tcontrol\ns3\ttreated\ns4\ttreated\n"
            cases = []
            # non-integer count
            c = _write(tmp / "bad_count.tsv", "gene_id\ts1\ts2\ts3\ts4\ng1\t1\t2\tX\t4\n")
            s = _write(tmp / "samples.tsv", base_samples)
            cases.append(("not a non-negative integer", c, s, {}, "control"))
            # negative count (fails the digits-only integer check)
            c2 = _write(tmp / "neg_count.tsv", "gene_id\ts1\ts2\ts3\ts4\ng1\t1\t2\t-1\t4\n")
            cases.append(("not a non-negative integer", c2, s, {}, "control"))
            # missing required columns
            s_bad = _write(tmp / "bad_samples.tsv", "sample\tcondition\ns1\ta\n")
            c3 = _write(tmp / "c3.tsv", "gene_id\ts1\ns1\t1\n")
            cases.append(("must contain 'sample' and 'group'", c3, s_bad, {}, "control"))
            # duplicate sample
            s_dup = _write(
                tmp / "dup_samples.tsv",
                "sample\tgroup\ns1\tcontrol\ns1\tcontrol\ns2\tcontrol\ns3\ttreated\ns4\ttreated\n",
            )
            cases.append(("duplicate sample ID", c, s_dup, {}, "control"))
            # sample mismatch between sheet and counts
            s_extra = _write(
                tmp / "extra_samples.tsv",
                "sample\tgroup\ns1\tcontrol\ns2\tcontrol\ns3\ttreated\ns4\ttreated\ns5\ttreated\n",
            )
            cases.append(("must match exactly", c, s_extra, {}, "control"))
            # duplicate gene ID
            c_dup = _write(
                tmp / "dup_gene.tsv",
                "gene_id\ts1\ts2\ts3\ts4\ng1\t1\t2\t3\t4\ng1\t1\t2\t3\t4\n",
            )
            cases.append(("duplicate gene ID", c_dup, s, {}, "control"))
            # blank line
            c_blank = _write(tmp / "blank.tsv", "gene_id\ts1\ts2\ts3\ts4\ng1\t1\t2\t3\t4\n\n")
            cases.append(("is blank", c_blank, s, {}, "control"))
            for idx, (fragment, counts, samples, extra, ref) in enumerate(cases):
                with self.subTest(idx=idx, fragment=fragment):
                    raw = {
                        "design": "two_group",
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(counts),
                        "pilot_samples": str(samples),
                        "reference_group": ref,
                    }
                    raw.update(extra)
                    with self.assertRaises(pa.PowerAnalysisError) as ctx:
                        pa.resolve_parameters(raw)
                    self.assertIn(fragment, str(ctx.exception))

            valid_counts, valid_samples = self._standard_pilot(tmp)
            # no replicated group
            one_each = _write(
                tmp / "one_each_samples.tsv",
                "sample\tgroup\ns1\tcontrol\ns2\ttreated\n",
            )
            one_counts = _write(tmp / "one_counts.tsv", "gene_id\ts1\ts2\ng1\t5\t7\n")
            with self.assertRaises(pa.PowerAnalysisError) as ctx:
                pa.resolve_parameters(
                    {
                        "design": "two_group",
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(one_counts),
                        "pilot_samples": str(one_each),
                        "reference_group": "control",
                    }
                )
            self.assertIn("at least 2 replicate samples", str(ctx.exception))

            # all-zero preferred counts -> zero denominator
            zero_counts = _write(
                tmp / "zero_counts.tsv",
                "gene_id\ts1\ts2\ts3\ts4\ng1\t0\t0\t0\t0\n",
            )
            sample4 = _write(
                tmp / "samples4.tsv",
                "sample\tgroup\ns1\tcontrol\ns2\tcontrol\ns3\ttreated\ns4\ttreated\n",
            )
            with self.assertRaises(pa.PowerAnalysisError) as ctx:
                pa.resolve_parameters(
                    {
                        "design": "two_group",
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(zero_counts),
                        "pilot_samples": str(sample4),
                        "reference_group": "control",
                    }
                )
            self.assertIn("zero denominator", str(ctx.exception))

            # missing reference_group
            with self.assertRaises(pa.PowerAnalysisError) as ctx:
                pa.resolve_parameters(
                    {
                        "design": "two_group",
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(valid_counts),
                        "pilot_samples": str(valid_samples),
                    }
                )
            self.assertIn("missing reference_group", str(ctx.exception))

            # nonexistent reference group
            with self.assertRaises(pa.PowerAnalysisError) as ctx:
                pa.resolve_parameters(
                    {
                        "design": "two_group",
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(valid_counts),
                        "pilot_samples": str(valid_samples),
                        "reference_group": "missing_group",
                    }
                )
            self.assertIn("not present in pilot_samples", str(ctx.exception))

            # zero reference mean
            ref_zero_counts = _write(
                tmp / "refzero_counts.tsv",
                "gene_id\ts1\ts2\ts3\ts4\ng1\t0\t0\t10\t12\n",
            )
            ref_zero_samples = _write(
                tmp / "refzero_samples.tsv",
                "sample\tgroup\ns1\tcontrol\ns2\tcontrol\ns3\ttreated\ns4\ttreated\n",
            )
            with self.assertRaises(pa.PowerAnalysisError) as ctx:
                pa.resolve_parameters(
                    {
                        "design": "two_group",
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(ref_zero_counts),
                        "pilot_samples": str(ref_zero_samples),
                        "reference_group": "control",
                    }
                )
            self.assertIn("zero mean count", str(ctx.exception))

            # one pilot file without the other
            with self.assertRaises(pa.PowerAnalysisError) as ctx:
                pa.resolve_parameters(
                    {
                        "design": "two_group",
                        "baseline_mean": 50,
                        "dispersion": 0.1,
                        "log2fc": 1.0,
                        "n_per_group": 4,
                        "simulations": 10,
                        "pilot_counts": str(valid_counts),
                    }
                )
            self.assertIn("must be supplied together", str(ctx.exception))

    def test_pilot_unused_and_partial_usage_are_recorded(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            counts, samples = self._standard_pilot(tmp)
            explicit = pa.resolve_parameters(
                {
                    "design": "two_group",
                    "baseline_mean": 50,
                    "dispersion": 0.1,
                    "log2fc": 1.0,
                    "n_per_group": 5,
                    "simulations": 10,
                    "pilot_counts": str(counts),
                    "pilot_samples": str(samples),
                    "reference_group": "control",
                }
            )
            self.assertEqual(explicit.parameter_sources["dispersion"], "explicit")
            self.assertEqual(explicit.parameter_sources["baseline_mean"], "explicit")
            self.assertEqual(explicit.pilot_estimation["used_for"], [])
            self.assertTrue(any("validated but not used" in w for w in explicit.warnings))
            self.assertEqual(len(explicit.input_files), 2)

            baseline_only = pa.resolve_parameters(
                {
                    "design": "two_group",
                    "dispersion": 0.1,
                    "log2fc": 1.0,
                    "n_per_group": 5,
                    "simulations": 10,
                    "pilot_counts": str(counts),
                    "pilot_samples": str(samples),
                    "reference_group": "control",
                }
            )
            self.assertEqual(baseline_only.parameter_sources["baseline_mean"], "pilot_mom")
            self.assertEqual(baseline_only.pilot_estimation["used_for"], ["baseline_mean"])
            self.assertIsNone(baseline_only.pilot_estimation["dispersion"])
            self.assertIsNotNone(baseline_only.pilot_estimation["baseline_mean"])

            dispersion_only = pa.resolve_parameters(
                {
                    "design": "two_group",
                    "groups": ["control", "treated"],
                    "group_means": [50, 100],
                    "n_per_group": 5,
                    "simulations": 10,
                    "pilot_counts": str(counts),
                    "pilot_samples": str(samples),
                }
            )
            self.assertEqual(dispersion_only.parameter_sources["dispersion"], "pilot_mom")
            self.assertIsNone(dispersion_only.baseline_mean)
            self.assertEqual(dispersion_only.pilot_estimation["used_for"], ["dispersion"])


class SimulationPowerTests(unittest.TestCase):
    def test_deterministic_seed_and_derived_rng_seed(self):
        params = pa.resolve_parameters(_base_raw(seed=11, simulations=150))
        ev1 = pa.simulate_power(params, 8)
        ev2 = pa.simulate_power(params, 8)
        self.assertEqual(ev1, ev2)
        expected_seed = int.from_bytes(
            hashlib.sha256(f"rtrans-power:{pa.POWER_TOOL_VERSION}:11:8".encode("utf-8")).digest()[
                :8
            ],
            "big",
        )
        self.assertEqual(ev1["rng_seed"], expected_seed)
        self.assertEqual(ev1["rng_seed"], pa.derive_rng_seed(11, 8))
        self.assertEqual(ev1["power"], ev1["rejections"] / ev1["simulations"])
        result1 = pa.run_power_analysis(params)
        result2 = pa.run_power_analysis(params)
        self.assertEqual(result1, result2)
        self.assertEqual(result1["power_at_n"], ev1)

    def test_different_seed_changes_stream_but_power_is_stable(self):
        base = _base_raw(log2fc=0.6, n_per_group=8, simulations=600)
        ev1 = pa.simulate_power(pa.resolve_parameters(dict(base, seed=1)), 8)
        ev2 = pa.simulate_power(pa.resolve_parameters(dict(base, seed=2)), 8)
        self.assertNotEqual(ev1["rng_seed"], ev2["rng_seed"])
        self.assertNotEqual(ev1["rejections"], ev2["rejections"])
        self.assertLess(abs(ev1["power"] - ev2["power"]), 0.15)
        for ev in (ev1, ev2):
            self.assertAlmostEqual(
                ev["monte_carlo_se"],
                math.sqrt(ev["power"] * (1.0 - ev["power"]) / ev["simulations"]),
                places=12,
            )
            self.assertLessEqual(ev["power_ci95_low"], ev["power"])
            self.assertGreaterEqual(ev["power_ci95_high"], ev["power"])

    def test_power_increases_with_n_effect_and_decreases_with_dispersion(self):
        base = {
            "design": "two_group",
            "baseline_mean": 50.0,
            "dispersion": 0.1,
            "log2fc": 0.7,
            "alpha": 0.05,
            "alternative": "two_sided",
            "simulations": 400,
        }
        n_values = [3, 5, 8, 12, 18]
        n_powers = [
            pa.simulate_power(pa.resolve_parameters(dict(base, n_per_group=n, seed=11)), n)["power"]
            for n in n_values
        ]
        self.assertEqual(n_powers, sorted(n_powers))
        self.assertEqual(len(set(n_powers)), len(n_powers))
        self.assertAlmostEqual(n_powers[0], 0.275, places=6)
        self.assertAlmostEqual(n_powers[-1], 0.98, places=6)

        effect_values = [0.0, 0.25, 0.5, 0.75, 1.0]
        effect_powers = [
            pa.simulate_power(
                pa.resolve_parameters(dict(base, log2fc=fc, n_per_group=8, seed=12)), 8
            )["power"]
            for fc in effect_values
        ]
        self.assertEqual(effect_powers, sorted(effect_powers))
        self.assertEqual(len(set(effect_powers)), len(effect_powers))
        self.assertLess(effect_powers[0], 0.15)
        self.assertAlmostEqual(effect_powers[0], 0.075, places=6)
        self.assertAlmostEqual(effect_powers[-1], 0.9525, places=6)

        dispersion_values = [0.01, 0.1, 0.5]
        dispersion_powers = [
            pa.simulate_power(
                pa.resolve_parameters(
                    dict(base, dispersion=phi, log2fc=0.6, n_per_group=10, seed=13)
                ),
                10,
            )["power"]
            for phi in dispersion_values
        ]
        self.assertGreater(dispersion_powers[0], dispersion_powers[1])
        self.assertGreater(dispersion_powers[1], dispersion_powers[2])
        self.assertGreater(dispersion_powers[0] - dispersion_powers[1], 0.1)
        self.assertGreater(dispersion_powers[1] - dispersion_powers[2], 0.1)

    def test_null_effect_is_calibrated_near_alpha(self):
        params = pa.resolve_parameters(
            _base_raw(log2fc=0.0, n_per_group=10, simulations=800, seed=21)
        )
        ev = pa.simulate_power(params, 10)
        self.assertEqual(ev["rejections"], 36)
        self.assertAlmostEqual(ev["power"], 0.045, places=12)
        self.assertLess(ev["power"], 0.10)

    def test_paired_gain_and_alternative_directions(self):
        paired = pa.resolve_parameters(
            {
                "design": "paired",
                "baseline_mean": 500,
                "dispersion": 0.1,
                "log2fc": 0.5,
                "n_per_group": 8,
                "simulations": 500,
                "seed": 15,
            }
        )
        unpaired = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 500,
                "dispersion": 0.1,
                "log2fc": 0.5,
                "n_per_group": 8,
                "simulations": 500,
                "seed": 15,
            }
        )
        paired_ev = pa.simulate_power(paired, 8)
        unpaired_ev = pa.simulate_power(unpaired, 8)
        self.assertGreater(paired_ev["power"], unpaired_ev["power"] + 0.2)
        self.assertEqual(paired_ev["residual_df"], 7)
        self.assertEqual(unpaired_ev["residual_df"], 14)
        details = pa.build_design_details(paired)
        self.assertIsNotNone(details["implied_within_subject_correlation"])

        alt_powers = {}
        for alt in pa.ALTERNATIVES:
            params = pa.resolve_parameters(
                _base_raw(
                    log2fc=0.5,
                    n_per_group=10,
                    simulations=500,
                    seed=14,
                    alternative=alt,
                )
            )
            alt_powers[alt] = pa.simulate_power(params, 10)["power"]
        self.assertGreater(alt_powers["greater"], alt_powers["two_sided"])
        self.assertGreater(alt_powers["two_sided"], alt_powers["less"])
        self.assertAlmostEqual(alt_powers["greater"], 0.722, places=6)
        self.assertAlmostEqual(alt_powers["two_sided"], 0.58, places=6)
        self.assertAlmostEqual(alt_powers["less"], 0.0, places=6)

    def test_degenerate_zero_variance_simulations_are_reported(self):
        params = pa.resolve_parameters(
            _base_raw(
                baseline_mean=0.02,
                log2fc=1.0,
                n_per_group=4,
                simulations=100,
                seed=16,
            )
        )
        ev = pa.simulate_power(params, 4)
        self.assertGreater(ev["degenerate_simulations"], 0)
        self.assertEqual(ev["degenerate_simulations"], 76)
        self.assertEqual(ev["rejections"], 0)
        self.assertEqual(ev["power"], 0.0)
        self.assertLessEqual(ev["degenerate_simulations"] + ev["rejections"], 100)

    def test_two_group_matches_multi_group_contrast(self):
        two = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 1.0,
                "n_per_group": 6,
                "simulations": 200,
                "seed": 11,
            }
        )
        multi = pa.resolve_parameters(
            {
                "design": "multi_group",
                "groups": ["reference", "treatment"],
                "group_means": [50, 100],
                "contrast": [-1, 1],
                "dispersion": 0.1,
                "n_per_group": 6,
                "simulations": 200,
                "seed": 11,
            }
        )
        ev_two = pa.simulate_power(two, 6)
        ev_multi = pa.simulate_power(multi, 6)
        self.assertEqual(ev_two["rejections"], ev_multi["rejections"])
        self.assertEqual(ev_two["power"], ev_multi["power"])
        self.assertEqual(ev_two["rng_seed"], ev_multi["rng_seed"])

    def test_multi_group_contrast_scaling_and_order_invariance(self):
        base = {
            "design": "multi_group",
            "groups": ["control", "mid", "treated"],
            "group_means": {"control": 50, "mid": 75, "treated": 150},
            "dispersion": 0.1,
            "n_per_group": 6,
            "simulations": 200,
            "seed": 5,
        }
        p1 = pa.resolve_parameters(dict(base, contrast={"control": -1, "mid": 0, "treated": 1}))
        p2 = pa.resolve_parameters(dict(base, contrast={"control": -2, "mid": 0, "treated": 2}))
        p3 = pa.resolve_parameters(
            {
                **base,
                "group_means": [50, 75, 150],
                "contrast": [-1, 0, 1],
            }
        )
        p4 = pa.resolve_parameters(dict(base, contrast={"control": -1, "treated": 1, "mid": 0}))
        ev1 = pa.simulate_power(p1, 6)
        ev2 = pa.simulate_power(p2, 6)
        ev3 = pa.simulate_power(p3, 6)
        ev4 = pa.simulate_power(p4, 6)
        self.assertEqual(ev1["rejections"], ev2["rejections"])
        self.assertAlmostEqual(ev1["power"], ev2["power"], places=12)
        self.assertEqual(ev1["rejections"], ev3["rejections"])
        self.assertEqual(ev1["rejections"], ev4["rejections"])

    def test_normal_approximation_reference_power(self):
        # Independent large-count delta-method normal approximation for a
        # two-group NB2 design on log2(count+1):
        #   Var(log2(X)) ~ (1/mu + phi) / (ln 2)^2,
        #   SE(diff) = sqrt((Var_ref + Var_treat) / n),
        #   power ~= Phi(|Delta|/SE - z_{1-alpha/2}) - Phi(-|Delta|/SE - z).
        mu = 1000.0
        phi = 0.05
        log2fc = 0.25
        n = 30
        mu_treat = mu * (2.0**log2fc)
        var_ref = (1.0 / mu + phi) / (math.log(2.0) ** 2)
        var_treat = (1.0 / mu_treat + phi) / (math.log(2.0) ** 2)
        se = math.sqrt((var_ref + var_treat) / n)
        z = 1.959963984540054
        phi_cdf = lambda x: 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))  # noqa: E731
        analytic = phi_cdf(log2fc / se - z) - phi_cdf(-log2fc / se - z)
        params = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": mu,
                "dispersion": phi,
                "log2fc": log2fc,
                "n_per_group": n,
                "simulations": 1000,
                "seed": 7,
            }
        )
        ev = pa.simulate_power(params, n)
        self.assertAlmostEqual(analytic, 0.8448, places=3)
        self.assertAlmostEqual(ev["power"], 0.839, places=4)
        self.assertLess(abs(ev["power"] - analytic), 0.05)

    def test_deterministic_golden_fixtures_all_designs(self):
        cases = [
            (
                "two_group",
                {
                    "design": "two_group",
                    "baseline_mean": 30,
                    "dispersion": 0.15,
                    "log2fc": 0.8,
                    "n_per_group": 8,
                    "simulations": 100,
                    "seed": 101,
                },
                {
                    "rejections": 61,
                    "power": 0.61,
                    "degenerate_simulations": 0,
                    "residual_df": 14,
                    "rng_seed": 16081370091719776242,
                },
            ),
            (
                "paired",
                {
                    "design": "paired",
                    "baseline_mean": 30,
                    "dispersion": 0.15,
                    "log2fc": 0.5,
                    "n_per_group": 6,
                    "simulations": 100,
                    "seed": 102,
                },
                {
                    "rejections": 66,
                    "power": 0.66,
                    "degenerate_simulations": 0,
                    "residual_df": 5,
                    "rng_seed": 15540707586797310881,
                },
            ),
            (
                "multi_group",
                {
                    "design": "multi_group",
                    "groups": ["control", "mid", "treated"],
                    "group_means": {"control": 30, "mid": 40, "treated": 60},
                    "contrast": {"control": -1, "mid": 0, "treated": 1},
                    "dispersion": 0.1,
                    "n_per_group": 5,
                    "simulations": 100,
                    "seed": 103,
                },
                {
                    "rejections": 77,
                    "power": 0.77,
                    "degenerate_simulations": 0,
                    "residual_df": 12,
                    "rng_seed": 16052121969027848299,
                },
            ),
        ]
        for label, raw, expected in cases:
            with self.subTest(design=label):
                params = pa.resolve_parameters(raw)
                ev = pa.simulate_power(params, raw["n_per_group"])
                self.assertEqual(ev["rejections"], expected["rejections"])
                self.assertAlmostEqual(ev["power"], expected["power"], places=12)
                self.assertEqual(ev["degenerate_simulations"], expected["degenerate_simulations"])
                self.assertEqual(ev["residual_df"], expected["residual_df"])
                self.assertEqual(ev["rng_seed"], expected["rng_seed"])

    def test_sample_size_explicit_grid_and_unreachable(self):
        params = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 0.9,
                "target_power": 0.8,
                "n_grid": [3, 5, 8, 12, 20],
                "simulations": 300,
                "seed": 17,
            }
        )
        result = pa.run_power_analysis(params)
        ss = result["sample_size"]
        self.assertEqual(result["analysis_mode"], "sample_size")
        self.assertEqual(ss["status"], "target_met")
        self.assertEqual(ss["minimal_n_per_group"], 8)
        self.assertEqual(ss["bounds"], {"kind": "explicit_n_grid", "n_grid": [3, 5, 8, 12, 20]})
        self.assertEqual(ss["evaluation_order"], [3, 5, 8, 12, 20])
        self.assertEqual([e["n_per_group"] for e in result["evaluations"]], [3, 5, 8, 12, 20])
        powers = [e["power"] for e in result["evaluations"]]
        self.assertEqual(powers, sorted(powers))
        self.assertLess(powers[0], 0.8)
        self.assertGreaterEqual(powers[2], 0.8)
        # Direct simulation at fixed n uses the same derived stream.
        direct = pa.simulate_power(params, 8)
        self.assertEqual(direct, result["evaluations"][2])

        params_bad = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 0.1,
                "target_power": 0.99,
                "n_grid": [3, 4],
                "simulations": 100,
                "seed": 2,
            }
        )
        result_bad = pa.run_power_analysis(params_bad)
        ss_bad = result_bad["sample_size"]
        self.assertEqual(ss_bad["status"], "target_unreachable_within_bounds")
        self.assertIsNone(ss_bad["minimal_n_per_group"])
        self.assertEqual([e["n_per_group"] for e in result_bad["evaluations"]], [3, 4])

    def test_sample_size_bisection_bounds(self):
        params = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 0.8,
                "target_power": 0.8,
                "min_n": 3,
                "max_n": 40,
                "simulations": 300,
                "seed": 18,
            }
        )
        result = pa.run_power_analysis(params)
        ss = result["sample_size"]
        self.assertEqual(ss["status"], "target_met")
        self.assertEqual(ss["minimal_n_per_group"], 7)
        self.assertEqual(
            ss["bounds"],
            {
                "kind": "integer_bounds",
                "min_n": 3,
                "max_n": 40,
                "method": "integer_bisection",
            },
        )
        evals = {e["n_per_group"]: e for e in result["evaluations"]}
        self.assertIn(40, evals)
        self.assertGreaterEqual(evals[7]["power"], 0.8)
        for n, ev in evals.items():
            if n < 7:
                self.assertLess(ev["power"], 0.8)
        direct = pa.simulate_power(params, 7)
        self.assertEqual(direct, evals[7])
        self.assertEqual(result, pa.run_power_analysis(params))

        unreachable = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 0.1,
                "target_power": 0.99,
                "min_n": 3,
                "max_n": 6,
                "simulations": 100,
                "seed": 2,
            }
        )
        result_unreachable = pa.run_power_analysis(unreachable)
        ss_u = result_unreachable["sample_size"]
        self.assertEqual(ss_u["status"], "target_unreachable_within_bounds")
        self.assertIsNone(ss_u["minimal_n_per_group"])
        self.assertEqual([e["n_per_group"] for e in result_unreachable["evaluations"]], [6])

        min_met = pa.resolve_parameters(
            {
                "design": "two_group",
                "baseline_mean": 50,
                "dispersion": 0.1,
                "log2fc": 0.8,
                "target_power": 0.2,
                "min_n": 3,
                "max_n": 40,
                "simulations": 200,
                "seed": 18,
            }
        )
        result_min = pa.run_power_analysis(min_met)
        self.assertEqual(result_min["sample_size"]["minimal_n_per_group"], 3)
        self.assertEqual(result_min["sample_size"]["status"], "target_met")


class ExportAndCliTests(unittest.TestCase):
    def _pilot_params_and_files(self, tmp: Path):
        counts_text = "gene_id\ts1\ts2\ts3\ts4\ts5\ts6\ng1\t10\t20\t30\t40\t50\t60\n"
        samples_text = (
            "sample\tgroup\n"
            "s1\tcontrol\ns2\tcontrol\ns3\tcontrol\n"
            "s4\ttreated\ns5\ttreated\ns6\ttreated\n"
        )
        counts, samples = _write_pilot(tmp, counts_text, samples_text)
        params = pa.resolve_parameters(
            {
                "design": "two_group",
                "log2fc": 1.0,
                "n_per_group": 5,
                "simulations": 80,
                "seed": 2,
                "pilot_counts": str(counts),
                "pilot_samples": str(samples),
                "reference_group": "control",
            }
        )
        return params, counts, samples

    def test_export_writes_report_table_and_manifest_with_hashes(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            params, counts, samples = self._pilot_params_and_files(tmp)
            result = pa.run_power_analysis(params)
            out = tmp / "out"
            manifest = pa.export_power_analysis(params, result, out)
            self.assertEqual(
                sorted(p.name for p in out.iterdir()),
                sorted(
                    [
                        pa.POWER_MANIFEST_FILENAME,
                        pa.POWER_REPORT_FILENAME,
                        pa.POWER_RESULTS_FILENAME,
                    ]
                ),
            )

            header, rows = _parse_tsv(out / pa.POWER_RESULTS_FILENAME)
            self.assertEqual(header, pa.POWER_RESULTS_COLUMNS)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            ev = result["power_at_n"]
            self.assertEqual(row["analysis_mode"], "power")
            self.assertEqual(row["design"], "two_group")
            self.assertEqual(int(row["n_per_group"]), 5)
            self.assertEqual(int(row["simulations"]), 80)
            self.assertEqual(int(row["rejections"]), ev["rejections"])
            self.assertAlmostEqual(float(row["power"]), ev["power"], places=6)
            self.assertAlmostEqual(float(row["alpha"]), 0.05, places=6)
            self.assertEqual(int(row["rng_seed"]), ev["rng_seed"])
            self.assertEqual(row["target_power"], "NA")
            self.assertEqual(row["meets_target"], "NA")

            report = (out / pa.POWER_REPORT_FILENAME).read_text(encoding="utf-8")
            self.assertIn("# RTrans prospective power / sample-size report", report)
            self.assertIn("## Supported scope", report)
            self.assertIn("## Assumptions", report)
            self.assertIn("## Scope and limitations", report)
            self.assertIn("gamma-Poisson", report)
            self.assertIn("weighted_method_of_moments_NB2_within_group", report)
            self.assertIn("## Software versions", report)
            self.assertIn(pa.POWER_TOOL_VERSION, report)

            manifest = json.loads((out / pa.POWER_MANIFEST_FILENAME).read_text(encoding="utf-8"))
            self.assertEqual(manifest["schema_version"], 1)
            self.assertEqual(manifest["kind"], "rtrans_power_manifest")
            self.assertEqual(manifest["status"], "ok")
            self.assertEqual(manifest["analysis_mode"], "power")
            self.assertEqual(manifest["tool"]["name"], pa.POWER_TOOL_NAME)
            self.assertEqual(manifest["tool"]["version"], pa.POWER_TOOL_VERSION)
            self.assertTrue(manifest["created_at"].endswith("Z"))
            self.assertEqual(manifest["parameters"]["resolved"], params.to_resolved_dict())
            self.assertEqual(manifest["parameters"]["sources"]["dispersion"], "pilot_mom")
            self.assertEqual(manifest["parameters"]["sources"]["baseline_mean"], "pilot_mom")
            self.assertEqual(
                manifest["scope"]["supported_designs"],
                ["two_group", "paired", "multi_group"],
            )
            self.assertFalse(manifest["scope"]["multiple_testing_correction"])
            self.assertTrue(any("gamma-Poisson" in a for a in manifest["assumptions"]))
            self.assertTrue(any("Monte Carlo" in item for item in manifest["limitations"]))
            self.assertEqual(
                manifest["pilot_estimation"]["used_for"],
                ["baseline_mean", "dispersion"],
            )
            self.assertIsNotNone(manifest["pilot_estimation"]["dispersion"]["formula"])
            self.assertEqual(manifest["software"]["python"]["version"], platform.python_version())
            self.assertEqual(manifest["software"]["tool"]["version"], pa.POWER_TOOL_VERSION)
            self.assertEqual(manifest["results"]["power_at_n"], ev)
            self.assertEqual(manifest["results"]["evaluations"], [ev])
            input_roles = {entry["role"]: entry for entry in manifest["inputs"]}
            self.assertEqual(set(input_roles), {"pilot_counts", "pilot_samples"})
            self.assertEqual(
                input_roles["pilot_counts"]["sha256"],
                hashlib.sha256(counts.read_bytes()).hexdigest(),
            )
            self.assertEqual(
                input_roles["pilot_samples"]["sha256"],
                hashlib.sha256(samples.read_bytes()).hexdigest(),
            )
            self.assertEqual(
                manifest["outputs"]["files"],
                [pa.POWER_REPORT_FILENAME, pa.POWER_RESULTS_FILENAME],
            )
            for filename in manifest["outputs"]["files"]:
                data = (out / filename).read_bytes()
                self.assertEqual(
                    manifest["outputs"]["sha256"][filename], hashlib.sha256(data).hexdigest()
                )
                self.assertEqual(manifest["outputs"]["file_sizes"][filename], len(data))

    def test_export_report_and_table_are_deterministic(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            params, _counts, _samples = self._pilot_params_and_files(tmp)
            result = pa.run_power_analysis(params)
            out1 = tmp / "out1"
            out2 = tmp / "out2"
            m1 = pa.export_power_analysis(params, result, out1)
            m2 = pa.export_power_analysis(params, result, out2)
            self.assertEqual(
                (out1 / pa.POWER_REPORT_FILENAME).read_bytes(),
                (out2 / pa.POWER_REPORT_FILENAME).read_bytes(),
            )
            self.assertEqual(
                (out1 / pa.POWER_RESULTS_FILENAME).read_bytes(),
                (out2 / pa.POWER_RESULTS_FILENAME).read_bytes(),
            )
            self.assertEqual(m1["results"], m2["results"])
            self.assertEqual(m1["parameters"], m2["parameters"])
            self.assertEqual(m1["outputs"], m2["outputs"])
            self.assertNotIn(
                "created_at", (out1 / pa.POWER_REPORT_FILENAME).read_text(encoding="utf-8")
            )

    def test_tracked_example_config_resolves(self):
        cfg_path = ROOT / "examples" / "power_analysis" / "example_config.yaml"
        self.assertTrue(cfg_path.is_file())
        params = pa.resolve_parameters(pa.load_config_file(cfg_path))
        self.assertEqual(params.mode, "sample_size")
        self.assertEqual(params.n_grid, (6, 8, 10, 12, 16, 20))
        self.assertEqual(params.groups, ("reference", "treatment"))
        self.assertAlmostEqual(params.dispersion, 0.1, places=12)
        self.assertEqual(params.target_power, 0.8)
        self.assertEqual(params.simulations, 1000)
        self.assertEqual(params.seed, 1)

    def test_cli_power_json_and_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "out"
            proc = _run_cli(
                [
                    "--design",
                    "two_group",
                    "--baseline-mean",
                    "50",
                    "--dispersion",
                    "0.1",
                    "--log2fc",
                    "0.8",
                    "--n-per-group",
                    "6",
                    "--simulations",
                    "120",
                    "--seed",
                    "4",
                    "--mode",
                    "power",
                    "--target-power",
                    "0.8",
                    "--out-dir",
                    out,
                    "--json",
                ],
                cwd=tmp,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stderr, "")
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "ok")
            self.assertEqual(payload["analysis_mode"], "power")
            self.assertEqual(payload["parameters"]["dispersion"], 0.1)
            self.assertAlmostEqual(
                payload["parameters"]["group_means"]["reference"], 50.0, places=12
            )
            self.assertAlmostEqual(
                payload["parameters"]["group_means"]["treatment"],
                50.0 * 2**0.8,
                places=12,
            )
            self.assertEqual(payload["parameter_sources"]["seed"], "cli")
            self.assertEqual(payload["parameter_sources"]["alpha"], "default")
            self.assertEqual(payload["parameter_sources"]["contrast"], "derived")
            ev = payload["results"]["power_at_n"]
            self.assertEqual(ev["rejections"], payload["results"]["evaluations"][0]["rejections"])
            self.assertEqual(ev["power"], ev["rejections"] / ev["simulations"])
            self.assertEqual(payload["results"]["meets_target"], ev["power"] >= 0.8)
            self.assertIsNotNone(payload["scope"])
            self.assertTrue(any("gamma-Poisson" in a for a in payload["assumptions"]))
            files = payload["outputs"]["files"]
            self.assertEqual(len(files), 3)
            for file_path in files:
                self.assertTrue(Path(file_path).is_file())
            self.assertEqual(payload["outputs"]["out_dir"], str(out.resolve()))
            manifest = json.loads((out / pa.POWER_MANIFEST_FILENAME).read_text(encoding="utf-8"))
            self.assertEqual(payload["outputs"]["manifest_created_at"], manifest["created_at"])
            self.assertEqual(manifest["results"]["power_at_n"], ev)
            self.assertEqual(manifest["parameters"]["sources"]["seed"], "cli")
            header, rows = _parse_tsv(out / pa.POWER_RESULTS_FILENAME)
            self.assertEqual(header, pa.POWER_RESULTS_COLUMNS)
            self.assertEqual(len(rows), 1)
            self.assertEqual(float(rows[0]["target_power"]), 0.8)
            self.assertEqual(rows[0]["meets_target"], "TRUE" if ev["power"] >= 0.8 else "FALSE")

    def test_cli_yaml_config_relative_pilot_and_cli_override(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            _write(
                tmp / "pilot_counts.tsv",
                "gene_id\ts1\ts2\ts3\ts4\ts5\ts6\ng1\t10\t20\t30\t40\t50\t60\n",
            )
            _write(
                tmp / "pilot_samples.tsv",
                "sample\tgroup\n"
                "s1\tcontrol\ns2\tcontrol\ns3\tcontrol\n"
                "s4\ttreated\ns5\ttreated\ns6\ttreated\n",
            )
            _write(
                tmp / "config.yaml",
                "design: two_group\n"
                "log2fc: 1.0\n"
                "pilot_counts: pilot_counts.tsv\n"
                "pilot_samples: pilot_samples.tsv\n"
                "reference_group: control\n"
                "n_per_group: 6\n"
                "simulations: 80\n"
                "seed: 5\n",
            )
            out = tmp / "out"
            proc = _run_cli(
                [
                    "--config",
                    "config.yaml",
                    "--seed",
                    "7",
                    "--out-dir",
                    "out",
                    "--json",
                ],
                cwd=tmp,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            params = payload["parameters"]
            self.assertAlmostEqual(params["dispersion"], 260.0 / 5800.0, places=12)
            self.assertAlmostEqual(params["baseline_mean"], 20.0, places=12)
            self.assertEqual(params["seed"], 7)
            self.assertEqual(payload["parameter_sources"]["design"], "config")
            self.assertEqual(payload["parameter_sources"]["seed"], "cli")
            self.assertEqual(payload["parameter_sources"]["dispersion"], "pilot_mom")
            self.assertEqual(payload["parameter_sources"]["baseline_mean"], "pilot_mom")
            input_roles = {entry["role"]: entry for entry in payload["inputs"]}
            self.assertEqual(set(input_roles), {"config", "pilot_counts", "pilot_samples"})
            self.assertEqual(input_roles["config"]["source"], "cli")
            self.assertEqual(
                input_roles["pilot_counts"]["path"],
                str((tmp / "pilot_counts.tsv").resolve()),
            )
            manifest = json.loads((out / pa.POWER_MANIFEST_FILENAME).read_text(encoding="utf-8"))
            self.assertEqual(manifest["parameters"]["resolved"]["seed"], 7)
            self.assertEqual(len(manifest["inputs"]), 3)
            report = (out / pa.POWER_REPORT_FILENAME).read_text(encoding="utf-8")
            self.assertIn("Pilot data estimation", report)
            self.assertIn("weighted_method_of_moments_NB2_within_group", report)

    def test_cli_json_config_multi_group_and_sample_size(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cfg = _write(
                tmp / "config.json",
                json.dumps(
                    {
                        "design": "multi_group",
                        "groups": ["control", "mid", "treated"],
                        "group_means": {"control": 50, "mid": 75, "treated": 120},
                        "contrast": {"control": -1, "mid": 0, "treated": 1},
                        "dispersion": 0.05,
                        "target_power": 0.7,
                        "n_grid": [3, 6, 12],
                        "simulations": 100,
                        "seed": 9,
                    }
                ),
            )
            out = tmp / "out"
            proc = _run_cli(["--config", cfg, "--out-dir", out, "--json"], cwd=tmp)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["analysis_mode"], "sample_size")
            ss = payload["results"]["sample_size"]
            self.assertEqual(ss["bounds"], {"kind": "explicit_n_grid", "n_grid": [3, 6, 12]})
            powers = [row["power"] for row in payload["results"]["evaluations"]]
            self.assertEqual(powers, sorted(powers))
            self.assertIn(ss["status"], {"target_met", "target_unreachable_within_bounds"})
            if ss["status"] == "target_met":
                self.assertGreaterEqual(
                    next(
                        e["power"]
                        for e in payload["results"]["evaluations"]
                        if e["n_per_group"] == ss["minimal_n_per_group"]
                    ),
                    0.7,
                )
                self.assertTrue(
                    all(
                        e["power"] < 0.7
                        for e in payload["results"]["evaluations"]
                        if e["n_per_group"] < ss["minimal_n_per_group"]
                    )
                )
            header, rows = _parse_tsv(out / pa.POWER_RESULTS_FILENAME)
            self.assertEqual(header, pa.POWER_RESULTS_COLUMNS)
            self.assertEqual(len(rows), 3)
            self.assertEqual([int(row["n_per_group"]) for row in rows], [3, 6, 12])
            self.assertTrue(all(row["design"] == "multi_group" for row in rows))
            self.assertTrue(all(row["analysis_mode"] == "sample_size" for row in rows))

            # CLI flags accept name=value pair specifications as well.
            proc2 = _run_cli(
                [
                    "--design",
                    "multi_group",
                    "--groups",
                    "control,mid,treated",
                    "--group-means",
                    "control=50,mid=75,treated=120",
                    "--contrast",
                    "control=-1,mid=0,treated=1",
                    "--dispersion",
                    "0.05",
                    "--n-per-group",
                    "5",
                    "--simulations",
                    "60",
                    "--seed",
                    "9",
                    "--json",
                ],
                cwd=tmp,
            )
            self.assertEqual(proc2.returncode, 0, proc2.stderr)
            payload2 = json.loads(proc2.stdout)
            self.assertEqual(
                payload2["parameters"]["contrast"],
                {"control": -1.0, "mid": 0.0, "treated": 1.0},
            )
            self.assertEqual(payload2["analysis_mode"], "power")

    def test_cli_unreachable_sample_size_exits_zero_with_status(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            proc = _run_cli(
                [
                    "--design",
                    "two_group",
                    "--baseline-mean",
                    "50",
                    "--dispersion",
                    "0.1",
                    "--log2fc",
                    "0.1",
                    "--target-power",
                    "0.99",
                    "--min-n",
                    "2",
                    "--max-n",
                    "4",
                    "--simulations",
                    "100",
                    "--seed",
                    "2",
                    "--json",
                ],
                cwd=tmp,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            ss = payload["results"]["sample_size"]
            self.assertEqual(ss["status"], "target_unreachable_within_bounds")
            self.assertIsNone(ss["minimal_n_per_group"])
            self.assertIsNone(payload["outputs"])

    def test_cli_errors_are_explicit_and_exit_1(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "out"
            cases = [
                (
                    [
                        "--design",
                        "two_group",
                        "--baseline-mean",
                        "50",
                        "--log2fc",
                        "1",
                        "--n-per-group",
                        "5",
                        "--out-dir",
                        out,
                    ],
                    "missing dispersion",
                ),
                (
                    [
                        "--design",
                        "two_group",
                        "--baseline-mean",
                        "50",
                        "--dispersion",
                        "0.1",
                        "--n-per-group",
                        "5",
                        "--out-dir",
                        out,
                    ],
                    "missing effect size",
                ),
                (["--out-dir", out], "missing design"),
                (["--config", tmp / "missing.json"], "config file not found"),
            ]
            for args, fragment in cases:
                with self.subTest(fragment=fragment):
                    proc = _run_cli(args, cwd=tmp)
                    self.assertEqual(proc.returncode, 1)
                    self.assertIn(fragment, proc.stderr)
                    self.assertEqual(proc.stdout, "")
            self.assertFalse(out.exists())

            bad_cfg = _write(
                tmp / "bad_config.json",
                json.dumps({"design": "two_group", "unknown_key": 1}),
            )
            proc = _run_cli(["--config", bad_cfg], cwd=tmp)
            self.assertEqual(proc.returncode, 1)
            self.assertIn("unknown parameter", proc.stderr)

            _write(tmp / "bad_counts.tsv", "gene_id\ts1\ts2\n g1\t1\tx\n")
            _write(tmp / "samples.tsv", "sample\tgroup\ns1\tcontrol\ns2\tcontrol\n")
            proc = _run_cli(
                [
                    "--design",
                    "two_group",
                    "--log2fc",
                    "1",
                    "--pilot-counts",
                    "bad_counts.tsv",
                    "--pilot-samples",
                    "samples.tsv",
                    "--reference-group",
                    "control",
                    "--n-per-group",
                    "4",
                    "--simulations",
                    "10",
                ],
                cwd=tmp,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertIn("not a non-negative integer", proc.stderr)

    def test_cli_help_version_and_argparse_usage_exit_2(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            help_proc = _run_cli(["--help"], cwd=tmp)
            self.assertEqual(help_proc.returncode, 0)
            self.assertIn("Requires explicit dispersion", help_proc.stdout)
            self.assertIn("multi_group", help_proc.stdout)
            self.assertIn("pilot-counts", help_proc.stdout)
            self.assertIn("Exit codes", help_proc.stdout)
            version_proc = _run_cli(["--version"], cwd=tmp)
            self.assertEqual(version_proc.returncode, 0)
            self.assertIn(pa.POWER_TOOL_VERSION, version_proc.stdout)
            bad_proc = _run_cli(["--design", "not_a_design"], cwd=tmp)
            self.assertEqual(bad_proc.returncode, 2)
            self.assertIn("invalid choice", bad_proc.stderr)


if __name__ == "__main__":
    unittest.main()
