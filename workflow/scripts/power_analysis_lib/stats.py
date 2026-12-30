"""Deterministic NB2 simulation, exact Poisson/Gamma primitives and power search."""

from __future__ import annotations

import hashlib
import math
import random
from typing import Any

from .constants import ALTERNATIVES, MIN_SIMULATIONS, POWER_TOOL_NAME, POWER_TOOL_VERSION
from .models import PowerAnalysisError, PowerParameters
from .params import _as_int


# ---------------------------------------------------------------------------
# Numerical primitives
# ---------------------------------------------------------------------------


def derive_rng_seed(seed: int, n_per_group: int) -> int:
    """Derive a deterministic per-n RNG seed from the base seed.

    Formula (stable for ``POWER_TOOL_VERSION``)::

        int.from_bytes(sha256(
            f"rtrans-power:{POWER_TOOL_VERSION}:{seed}:{n_per_group}".encode()
        ).digest()[:8], "big")
    """
    payload = f"{POWER_TOOL_NAME}:{POWER_TOOL_VERSION}:{seed}:{n_per_group}".encode("utf-8")
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


_AD_A0 = -0.5
_AD_A1 = 0.3333333
_AD_A2 = -0.2500068
_AD_A3 = 0.2000118
_AD_A4 = -0.1661269
_AD_A5 = 0.1421878
_AD_A6 = -0.1384794
_AD_A7 = 0.1250060
_AD_FACT = (1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0)
_ONE_SQRT_2PI = 0.3989422804014327


def _ad_step_f_accept(
    pois: int,
    mu: float,
    s: float,
    omega: float,
    c: float,
    c0: float,
    c1: float,
    c2: float,
    c3: float,
    *,
    kflag: int,
    u: float,
    e_value: float,
) -> bool:
    """Acceptance step F/Q/H of the Ahrens-Dieter (1982) algorithm."""
    fk = float(pois)
    difmuk = mu - fk
    if pois < 10:
        px = -mu
        py = (mu**pois) / _AD_FACT[pois]
    else:
        delta = (1.0 / 12.0) / fk
        delta = delta * (1.0 - 4.8 * delta * delta)
        v = difmuk / fk
        if abs(v) <= 0.25:
            poly = 0.0
            for coefficient in (
                _AD_A7,
                _AD_A6,
                _AD_A5,
                _AD_A4,
                _AD_A3,
                _AD_A2,
                _AD_A1,
                _AD_A0,
            ):
                poly = poly * v + coefficient
            px = fk * v * v * poly - delta
        else:
            px = fk * math.log(1.0 + v) - difmuk - delta
        py = _ONE_SQRT_2PI / math.sqrt(fk)
    x = (0.5 - difmuk) / s
    x *= x
    fx = -0.5 * x
    fy = omega * (((c3 * x + c2) * x + c1) * x + c0)
    if kflag > 0:
        base = py * math.exp(px) - fy * math.exp(fx)
        if base <= 0.0:
            return False
        lhs = c * abs(u)
        if lhs <= 0.0:
            return True
        return math.log(lhs) <= e_value + math.log(base)
    # Step Q (quotient acceptance): fy*(1-u) <= py*exp(px-fx)
    lhs_q = fy * (1.0 - u)
    if lhs_q <= 0.0:
        return True
    return math.log(lhs_q) <= math.log(py) + px - fx


def draw_poisson(rng: random.Random, lam: float) -> int:
    """Draw an exact Poisson(lam) variate using only standard-library RNG.

    Knuth's multiplication/inversion method is used for ``lam < 10``.  For
    ``lam >= 10`` the exact modified-normal rejection algorithm of Ahrens and
    Dieter (1982, ACM TOMS 8:163-179) is used: normal proposal with immediate
    acceptance/squeeze (steps N/I/S) followed by majorizing hat/quotient
    acceptance (steps P/Q/H).
    """
    if not math.isfinite(lam) or lam < 0.0:
        raise PowerAnalysisError(f"Poisson intensity must be finite and >= 0, got {lam!r}")
    if lam == 0.0:
        return 0
    if lam < 10.0:
        limit = math.exp(-lam)
        k = 0
        p = 1.0
        while p > limit:
            k += 1
            p *= rng.random()
        return k - 1

    mu = lam
    s = math.sqrt(mu)
    d = 6.0 * mu * mu
    big_l = math.floor(mu - 1.1484)
    omega = _ONE_SQRT_2PI / s
    b1 = (1.0 / 24.0) / mu
    b2 = 0.3 * b1 * b1
    c3 = (1.0 / 7.0) * b1 * b2
    c2 = b2 - 15.0 * c3
    c1 = b1 - 6.0 * b2 + 45.0 * c3
    c0 = 1.0 - b1 + 3.0 * b2 - 15.0 * c3
    c = 0.1069 / mu

    g = mu + s * rng.gauss(0.0, 1.0)
    if g >= 0.0:
        pois = int(math.floor(g))
        if pois >= big_l:
            return pois
        difmuk = mu - pois
        u = rng.random()
        if d * u >= difmuk * difmuk * difmuk:
            return pois
        if _ad_step_f_accept(
            pois,
            mu,
            s,
            omega,
            c,
            c0,
            c1,
            c2,
            c3,
            kflag=0,
            u=u,
            e_value=0.0,
        ):
            return pois

    while True:
        e_value = -math.log(1.0 - rng.random())
        u = 2.0 * rng.random() - 1.0
        t = 1.8 + (e_value if u >= 0.0 else -e_value)
        if t <= -0.6744:
            continue
        pois = int(math.floor(mu + s * t))
        if _ad_step_f_accept(
            pois,
            mu,
            s,
            omega,
            c,
            c0,
            c1,
            c2,
            c3,
            kflag=1,
            u=u,
            e_value=e_value,
        ):
            return pois


def _draw_gamma_frailty(rng: random.Random, dispersion: float) -> float:
    if dispersion == 0.0:
        return 1.0
    shape = 1.0 / dispersion
    value = rng.gammavariate(shape, dispersion)
    if not math.isfinite(value) or value < 0.0:
        raise PowerAnalysisError(f"non-finite gamma frailty drawn for dispersion={dispersion!r}")
    return value


def draw_nb2_count(rng: random.Random, mean: float, dispersion: float) -> int:
    """Draw one NB2 count: Poisson(mean * G), G ~ Gamma(1/phi, scale=phi).

    For ``dispersion == 0`` the count is Poisson(mean).
    """
    if not math.isfinite(mean) or mean < 0.0:
        raise PowerAnalysisError(f"NB2 mean must be finite and >= 0, got {mean!r}")
    if not math.isfinite(dispersion) or dispersion < 0.0:
        raise PowerAnalysisError(f"NB2 dispersion must be finite and >= 0, got {dispersion!r}")
    frailty = _draw_gamma_frailty(rng, dispersion)
    lam = mean * frailty
    if not math.isfinite(lam):
        raise PowerAnalysisError(
            f"non-finite Poisson intensity ({mean!r} * frailty {frailty!r}) during NB2 simulation"
        )
    return draw_poisson(rng, lam)


def _betacf(a: float, b: float, x: float) -> float:
    max_iter = 300
    eps = 3.0e-14
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)
    )
    bt = math.exp(log_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _t_pvalue_core(t: float, df: float, alternative: str) -> float:
    if t == 0.0:
        return 1.0 if alternative == "two_sided" else 0.5
    t2 = t * t
    if math.isinf(t2):
        ib = 0.0
    else:
        x = df / (df + t2)
        ib = _regularized_incomplete_beta(df / 2.0, 0.5, x)
    if alternative == "two_sided":
        p = ib
    elif alternative == "greater":
        p = 0.5 * ib if t > 0.0 else 1.0 - 0.5 * ib
    else:  # less
        p = 1.0 - 0.5 * ib if t > 0.0 else 0.5 * ib
    if p < 0.0:
        return 0.0
    if p > 1.0:
        return 1.0
    return p


def t_pvalue(t: float, df: float, alternative: str = "two_sided") -> float:
    """Student t p-value for a statistic ``t`` with ``df`` degrees of freedom.

    ``alternative`` is ``two_sided`` (default), ``greater`` (P[T >= t]) or
    ``less`` (P[T <= t]).  Uses the regularized incomplete beta function.
    """
    if isinstance(df, bool) or not isinstance(df, (int, float)) or not math.isfinite(df) or df <= 0:
        raise PowerAnalysisError(f"df must be a finite number > 0, got {df!r}")
    if isinstance(t, bool) or not isinstance(t, (int, float)) or not math.isfinite(t):
        raise PowerAnalysisError(f"t statistic must be finite, got {t!r}")
    if alternative not in ALTERNATIVES:
        raise PowerAnalysisError(
            f"unsupported alternative {alternative!r}; expected one of {', '.join(ALTERNATIVES)}"
        )
    return _t_pvalue_core(float(t), float(df), alternative)


def _wilson_interval(successes: int, trials: int) -> tuple[float, float]:
    z = 1.959963984540054
    p = successes / trials
    denom = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * trials)) / trials) / denom
    lower = max(0.0, center - half)
    upper = min(1.0, center + half)
    if successes == 0:
        lower = 0.0
    if successes == trials:
        upper = 1.0
    return lower, upper


# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------


def _residual_df(design: str, n_groups: int, n_per_group: int) -> int:
    if design == "paired":
        return n_per_group - 1
    return n_groups * n_per_group - n_groups


def simulate_power(
    params: PowerParameters,
    n_per_group: int,
    *,
    simulations: int | None = None,
) -> dict[str, Any]:
    """Estimate power for one fixed per-group sample size by simulation."""
    n = _as_int(n_per_group, "n_per_group", minimum=2)
    sims = _as_int(
        simulations if simulations is not None else params.simulations,
        "simulations",
        minimum=MIN_SIMULATIONS,
    )
    groups = params.groups
    if params.design == "paired" and len(groups) != 2:
        raise PowerAnalysisError("paired design requires exactly two groups/conditions")
    mus = [params.group_means[g] for g in groups]
    cs = [params.contrast[g] for g in groups]
    phi = params.dispersion
    df = _residual_df(params.design, len(groups), n)
    if df <= 0:
        raise PowerAnalysisError(
            f"residual degrees of freedom must be > 0 for n_per_group={n} (design={params.design})"
        )
    seed = derive_rng_seed(params.seed, n)
    rng = random.Random(seed)
    rejections = 0
    degenerate = 0
    alpha = params.alpha
    alternative = params.alternative

    if params.design == "paired":
        mu_ref = params.group_means[groups[0]]
        mu_treat = params.group_means[groups[1]]
        for _ in range(sims):
            diffs: list[float] = []
            for _subject in range(n):
                frailty = _draw_gamma_frailty(rng, phi)
                lam_ref = mu_ref * frailty
                lam_treat = mu_treat * frailty
                if not (math.isfinite(lam_ref) and math.isfinite(lam_treat)):
                    raise PowerAnalysisError(
                        "non-finite Poisson intensity during paired simulation"
                    )
                x_ref = draw_poisson(rng, lam_ref)
                x_treat = draw_poisson(rng, lam_treat)
                diffs.append(math.log2(x_treat + 1.0) - math.log2(x_ref + 1.0))
            mean_d = sum(diffs) / n
            if max(diffs) == min(diffs):
                ss = 0.0
            else:
                ss = sum((d - mean_d) ** 2 for d in diffs)
            s2 = ss / df
            if s2 <= 0.0:
                degenerate += 1
                continue
            se = math.sqrt(s2 / n)
            if se <= 0.0:
                degenerate += 1
                continue
            t_stat = mean_d / se
            if not math.isfinite(t_stat):
                degenerate += 1
                continue
            if _t_pvalue_core(t_stat, float(df), alternative) <= alpha:
                rejections += 1
    else:
        sum_c2_over_n = sum(c * c for c in cs) / n
        for _ in range(sims):
            theta = 0.0
            ss_total = 0.0
            for g_idx, mu in enumerate(mus):
                ys: list[float] = []
                for _sample in range(n):
                    frailty = _draw_gamma_frailty(rng, phi)
                    lam = mu * frailty
                    if not math.isfinite(lam):
                        raise PowerAnalysisError("non-finite Poisson intensity during simulation")
                    x = draw_poisson(rng, lam)
                    ys.append(math.log2(x + 1.0))
                group_mean = sum(ys) / n
                if max(ys) == min(ys):
                    ss_g = 0.0
                else:
                    ss_g = sum((y - group_mean) ** 2 for y in ys)
                theta += cs[g_idx] * group_mean
                ss_total += ss_g
            s2 = ss_total / df
            if s2 <= 0.0:
                degenerate += 1
                continue
            se = math.sqrt(s2 * sum_c2_over_n)
            if se <= 0.0:
                degenerate += 1
                continue
            t_stat = theta / se
            if not math.isfinite(t_stat):
                degenerate += 1
                continue
            if _t_pvalue_core(t_stat, float(df), alternative) <= alpha:
                rejections += 1

    power = rejections / sims
    mc_se = math.sqrt(power * (1.0 - power) / sims)
    ci_low, ci_high = _wilson_interval(rejections, sims)
    return {
        "n_per_group": n,
        "simulations": sims,
        "alpha": alpha,
        "alternative": alternative,
        "residual_df": df,
        "rejections": rejections,
        "power": power,
        "monte_carlo_se": mc_se,
        "power_ci95_low": ci_low,
        "power_ci95_high": ci_high,
        "degenerate_simulations": degenerate,
        "rng_seed": seed,
        "test": (
            "paired_t_log2_count_plus1"
            if params.design == "paired"
            else "ols_contrast_t_log2_count_plus1"
        ),
    }


def run_power_analysis(params: PowerParameters) -> dict[str, Any]:
    """Run the resolved power calculation or sample-size search."""
    if params.mode == "power":
        assert params.n_per_group is not None
        ev = simulate_power(params, params.n_per_group)
        meets_target = None
        if params.target_power is not None:
            meets_target = ev["power"] >= params.target_power
        return {
            "analysis_mode": "power",
            "evaluations": [ev],
            "power_at_n": ev,
            "sample_size": None,
            "meets_target": meets_target,
        }

    if params.target_power is None:
        raise PowerAnalysisError("sample_size mode requires target_power")
    target = params.target_power
    cache: dict[int, dict[str, Any]] = {}
    trace: list[int] = []

    def evaluate(n: int) -> dict[str, Any]:
        if n not in cache:
            cache[n] = simulate_power(params, n)
            trace.append(n)
        return cache[n]

    if params.n_grid is not None:
        grid = list(params.n_grid)
        for candidate in grid:
            evaluate(candidate)
        minimal: int | None = None
        for candidate in grid:
            if cache[candidate]["power"] >= target:
                minimal = candidate
                break
        status = "target_met" if minimal is not None else "target_unreachable_within_bounds"
        bounds: dict[str, Any] = {"kind": "explicit_n_grid", "n_grid": grid}
    else:
        assert params.min_n is not None and params.max_n is not None
        min_n = params.min_n
        max_n = params.max_n
        max_eval = evaluate(max_n)
        if max_eval["power"] < target:
            minimal = None
            status = "target_unreachable_within_bounds"
        else:
            min_eval = evaluate(min_n)
            if min_eval["power"] >= target:
                minimal = min_n
                status = "target_met"
            else:
                lo = min_n
                hi = max_n
                while lo + 1 < hi:
                    mid = (lo + hi) // 2
                    mid_eval = evaluate(mid)
                    if mid_eval["power"] >= target:
                        hi = mid
                    else:
                        lo = mid
                minimal = hi
                status = "target_met"
        bounds = {
            "kind": "integer_bounds",
            "min_n": min_n,
            "max_n": max_n,
            "method": "integer_bisection",
        }

    evaluations = [cache[n] for n in sorted(cache)]
    sample_size = {
        "target_power": target,
        "status": status,
        "minimal_n_per_group": minimal,
        "bounds": bounds,
        "n_evaluations": len(evaluations),
        "evaluation_order": trace,
    }
    return {
        "analysis_mode": "sample_size",
        "evaluations": evaluations,
        "power_at_n": None,
        "sample_size": sample_size,
        "meets_target": None,
    }
