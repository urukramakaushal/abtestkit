"""abtestkit: significance test, Bayesian comparison, sample size and SRM check for A/B tests.

Standard library only.
"""
import math
import random
from statistics import NormalDist

_N = NormalDist()


def _check(conv, n):
    if n <= 0:
        raise ValueError("visitors must be greater than 0")
    if conv < 0 or conv > n:
        raise ValueError(f"conversions must be between 0 and visitors (got {conv} of {n})")


def ab_test(conv_a, n_a, conv_b, n_b, alpha=0.05):
    """Two-sided two-proportion z-test (pooled) with an unpooled confidence interval."""
    _check(conv_a, n_a)
    _check(conv_b, n_b)
    pa, pb = conv_a / n_a, conv_b / n_b
    pool = (conv_a + conv_b) / (n_a + n_b)
    se_pool = math.sqrt(pool * (1 - pool) * (1 / n_a + 1 / n_b))
    diff = pb - pa
    z = diff / se_pool if se_pool > 0 else 0.0
    p = math.erfc(abs(z) / math.sqrt(2))  # accurate even for tiny p-values
    se = math.sqrt(pa * (1 - pa) / n_a + pb * (1 - pb) / n_b)
    zc = _N.inv_cdf(1 - alpha / 2)
    warnings = []
    for name, c, n in (("A", conv_a, n_a), ("B", conv_b, n_b)):
        if min(c, n - c) < 10:
            warnings.append(f"Group {name} has fewer than 10 conversions or non-conversions; the z-test may be unreliable.")
    return {
        "a": {"conversions": conv_a, "n": n_a, "rate": pa},
        "b": {"conversions": conv_b, "n": n_b, "rate": pb},
        "alpha": alpha, "diff": diff, "relative_lift": diff / pa if pa > 0 else None,
        "ci": (diff - zc * se, diff + zc * se), "z": z, "p_value": p,
        "significant": p < alpha, "warnings": warnings,
    }


def bayesian(conv_a, n_a, conv_b, n_b, samples=100_000, seed=0):
    """Monte Carlo over Beta(1+conversions, 1+failures) posteriors (uniform prior)."""
    _check(conv_a, n_a)
    _check(conv_b, n_b)
    rng = random.Random(seed)
    a1, a2 = 1 + conv_a, 1 + n_a - conv_a
    b1, b2 = 1 + conv_b, 1 + n_b - conv_b
    wins, lift, loss = 0, 0.0, 0.0
    for _ in range(samples):
        a, b = rng.betavariate(a1, a2), rng.betavariate(b1, b2)
        wins += b > a
        lift += (b - a) / a
        loss += max(a - b, 0.0)
    return {"prob_b_beats_a": wins / samples, "expected_relative_lift": lift / samples,
            "expected_loss_if_ship_b": loss / samples, "samples": samples}


def sample_size(baseline, mde, alpha=0.05, power_=0.8, relative=True):
    """Visitors needed per variant to detect `mde` with a two-sided test."""
    if not 0 < baseline < 1:
        raise ValueError("baseline must be between 0 and 1 (e.g. 0.10 for 10%)")
    target = baseline * (1 + mde) if relative else baseline + mde
    if not 0 < target < 1:
        raise ValueError("baseline plus the effect must stay between 0 and 1")
    if target == baseline:
        raise ValueError("the effect size cannot be zero")
    za, zb = _N.inv_cdf(1 - alpha / 2), _N.inv_cdf(power_)
    pbar = (baseline + target) / 2
    num = (za * math.sqrt(2 * pbar * (1 - pbar)) + zb * math.sqrt(baseline * (1 - baseline) + target * (1 - target))) ** 2
    n = math.ceil(num / (target - baseline) ** 2)
    return {"baseline": baseline, "target": target, "alpha": alpha, "power": power_,
            "n_per_variant": n, "total": 2 * n}


def power(n, p1, p2, alpha=0.05):
    """Power of the two-sided test with n visitors per variant."""
    za = _N.inv_cdf(1 - alpha / 2)
    pbar = (p1 + p2) / 2
    se0 = math.sqrt(2 * pbar * (1 - pbar) / n)
    se1 = math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / n)
    return _N.cdf((abs(p2 - p1) - za * se0) / se1)


def days_needed(n_per_variant, daily_visitors, variants=2, traffic_share=1.0):
    return math.ceil(n_per_variant * variants / (daily_visitors * traffic_share))


def srm_check(n_a, n_b, ratio=0.5, threshold=0.001):
    """Sample ratio mismatch: did traffic split the way you intended?"""
    total = n_a + n_b
    if total <= 0 or not 0 < ratio < 1:
        raise ValueError("need visitors > 0 and a ratio between 0 and 1")
    z = (n_a - total * ratio) / math.sqrt(total * ratio * (1 - ratio))
    p = math.erfc(abs(z) / math.sqrt(2))  # accurate even for tiny p-values
    return {"n_a": n_a, "n_b": n_b, "expected_a": total * ratio, "expected_b": total * (1 - ratio),
            "ratio": ratio, "z": z, "p_value": p, "mismatch": p < threshold}


def _beta_pdf(x, a, b):
    return math.exp((a - 1) * math.log(x) + (b - 1) * math.log(1 - x)
                    - (math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)))


def posterior_curves(conv_a, n_a, conv_b, n_b, points=200):
    """x values and the two posterior densities, for plotting."""
    params = []
    lo, hi = 1.0, 0.0
    for c, n in ((conv_a, n_a), (conv_b, n_b)):
        a, b = 1 + c, 1 + n - c
        m = a / (a + b)
        sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
        params.append((a, b))
        lo, hi = min(lo, m - 5 * sd), max(hi, m + 5 * sd)
    lo, hi = max(lo, 1e-6), min(hi, 1 - 1e-6)
    xs = [lo + (hi - lo) * i / (points - 1) for i in range(points)]
    return xs, [[_beta_pdf(x, *pr) for x in xs] for pr in params]


def analyze_test(conv_a, n_a, conv_b, n_b, alpha=0.05, ratio=0.5, samples=100_000):
    res = ab_test(conv_a, n_a, conv_b, n_b, alpha)
    res["bayes"] = bayesian(conv_a, n_a, conv_b, n_b, samples)
    res["srm"] = srm_check(n_a, n_b, ratio)
    return res


def _fmt_p(p):
    return "<0.0001" if p < 1e-4 else f"{p:.4f}"


def _pp(x):
    return f"{x * 100:+.2f} pp"


def format_test(r):
    a, b = r["a"], r["b"]
    lines = [f"A/B test result (two-sided z-test, alpha={r['alpha']})", "",
             f"  {'':<14}{'visitors':>10}{'conversions':>13}{'rate':>9}",
             f"  {'A (control)':<14}{a['n']:>10,}{a['conversions']:>13,}{a['rate']:>9.2%}",
             f"  {'B (variant)':<14}{b['n']:>10,}{b['conversions']:>13,}{b['rate']:>9.2%}", ""]
    rel = f"  (relative {r['relative_lift']:+.1%})" if r["relative_lift"] is not None else ""
    lines.append(f"  Difference (B - A): {_pp(r['diff'])}{rel}")
    lines.append(f"  {1 - r['alpha']:.0%} CI for difference: {_pp(r['ci'][0])} to {_pp(r['ci'][1])}")
    lines.append(f"  z = {r['z']:.3f}    p-value = {_fmt_p(r['p_value'])}")
    if r["significant"]:
        better = "better" if r["diff"] > 0 else "worse"
        lines.append(f"  Verdict: B is {better} than A, and the difference is statistically significant.")
    else:
        lines.append(f"  Verdict: not statistically significant at alpha={r['alpha']}. "
                     "Either there is no difference or you need more data.")
    bz = r["bayes"]
    lines += ["", f"  Bayesian (uniform prior): P(B beats A) = {bz['prob_b_beats_a']:.1%}",
              f"    expected relative lift {bz['expected_relative_lift']:+.1%}, "
              f"expected loss if you ship B: {bz['expected_loss_if_ship_b'] * 100:.3f} pp", ""]
    s = r["srm"]
    if s["mismatch"]:
        lines.append(f"  ⚠ SAMPLE RATIO MISMATCH: A got {s['n_a']:,} and B got {s['n_b']:,} visitors but a "
                     f"{s['ratio']:.0%}/{1 - s['ratio']:.0%} split was expected (p={s['p_value']:.2g}).")
        lines.append("    Fix the traffic split before trusting any result above.")
    else:
        share = s["n_a"] / (s["n_a"] + s["n_b"])
        lines.append(f"  Traffic split looks fine (A {share:.1%} / B {1 - share:.1%}, SRM p={s['p_value']:.2f}).")
    for w in r["warnings"]:
        lines.append(f"  ! {w}")
    lines.append("  Tip: fix the sample size up front. Stopping the moment p < 0.05 inflates false positives.")
    return "\n".join(lines)


def format_size(r, daily=None):
    rel = (r["target"] - r["baseline"]) / r["baseline"]
    lines = [f"Sample size ({1 - r['alpha']:.0%} confidence, {r['power']:.0%} power, two-sided)", "",
             f"  Baseline rate:    {r['baseline']:.2%}",
             f"  Rate to detect:   {r['target']:.2%}  ({_pp(r['target'] - r['baseline'])}, relative {rel:+.1%})",
             f"  Per variant:      {r['n_per_variant']:,} visitors",
             f"  Total (A + B):    {r['total']:,} visitors"]
    if daily:
        lines.append(f"  Duration:         about {days_needed(r['n_per_variant'], daily)} day(s) at {daily:,} visitors/day")
    return "\n".join(lines)


def format_srm(r):
    head = (f"Sample ratio check: A {r['n_a']:,} / B {r['n_b']:,} "
            f"(expected {r['expected_a']:,.0f} / {r['expected_b']:,.0f})")
    verdict = ("MISMATCH: traffic did not split as intended. Do not trust the A/B result until this is fixed."
               if r["mismatch"] else "OK: no evidence of a broken split.")
    return f"{head}\n  z = {r['z']:.3f}   p-value = {r['p_value']:.4g}\n  {verdict}"
