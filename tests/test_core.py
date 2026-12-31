import math
from statistics import NormalDist

from abtestkit.cli import main
from abtestkit.core import (ab_test, bayesian, posterior_curves, power, sample_size, srm_check)


def raises(exc, fn, *args, **kw):
    try:
        fn(*args, **kw)
    except exc:
        return True
    return False


def test_ztest_matches_hand_calculation():
    r = ab_test(100, 1000, 120, 1000)
    # pooled p = 0.11, se = sqrt(.11*.89*2/1000), z = .02/se
    assert abs(r["z"] - 1.4291) < 1e-3
    assert abs(r["p_value"] - 0.1530) < 1e-3
    assert not r["significant"]
    lo, hi = r["ci"]
    assert abs(lo - (-0.00741)) < 1e-4 and abs(hi - 0.04741) < 1e-4
    assert abs(r["relative_lift"] - 0.2) < 1e-9


def test_significant_and_direction():
    r = ab_test(100, 1000, 160, 1000)
    assert r["significant"] and r["diff"] > 0
    assert ab_test(160, 1000, 100, 1000)["diff"] < 0


def test_identical_groups():
    r = ab_test(50, 500, 50, 500)
    assert r["z"] == 0 and r["p_value"] == 1.0


def test_zero_conversions_does_not_crash():
    r = ab_test(0, 100, 0, 100)
    assert r["p_value"] == 1.0 and r["relative_lift"] is None


def test_small_sample_warning():
    assert ab_test(2, 50, 5, 50)["warnings"]
    assert not ab_test(100, 1000, 120, 1000)["warnings"]


def test_input_validation():
    assert raises(ValueError, ab_test, 5, 0, 1, 10)
    assert raises(ValueError, ab_test, 11, 10, 1, 10)
    assert raises(ValueError, ab_test, -1, 10, 1, 10)
    assert raises(ValueError, sample_size, 1.5, 0.1)
    assert raises(ValueError, sample_size, 0.5, 0.0)
    assert raises(ValueError, sample_size, 0.9, 0.5)  # target above 100%


def test_sample_size_reaches_target_power():
    for base, mde in ((0.05, 0.20), (0.10, 0.10), (0.30, 0.05)):
        s = sample_size(base, mde)
        n = s["n_per_variant"]
        assert power(n, base, s["target"]) >= 0.8
        assert power(n - 1, base, s["target"]) < 0.8 + 1e-3  # and it is not wildly oversized
    assert 8000 < sample_size(0.05, 0.20)["n_per_variant"] < 8300  # known ballpark for 5% -> 6%


def test_absolute_vs_relative_mde():
    rel = sample_size(0.10, 0.20)
    ab = sample_size(0.10, 0.02, relative=False)
    assert abs(rel["target"] - 0.12) < 1e-12 and abs(ab["target"] - 0.12) < 1e-12
    assert rel["n_per_variant"] == ab["n_per_variant"]


def test_smaller_effect_needs_more_data():
    assert sample_size(0.10, 0.05)["n_per_variant"] > sample_size(0.10, 0.20)["n_per_variant"]


def test_srm():
    ok = srm_check(5000, 5200)
    assert abs(ok["z"] - (-100 / math.sqrt(10200 * 0.25))) < 1e-9 and not ok["mismatch"]
    assert srm_check(4000, 6000)["mismatch"]
    assert not srm_check(3000, 7000, ratio=0.3)["mismatch"]  # matches a 30/70 design


def test_bayesian_sanity():
    same = bayesian(100, 1000, 100, 1000, samples=40_000)
    assert abs(same["prob_b_beats_a"] - 0.5) < 0.02
    assert bayesian(100, 1000, 200, 1000, samples=5_000)["prob_b_beats_a"] > 0.999
    # cross-check against the normal approximation of the posterior difference
    r = bayesian(100, 1000, 120, 1000, samples=60_000)
    def mv(c, n):
        a, b = 1 + c, 1 + n - c
        return a / (a + b), a * b / ((a + b) ** 2 * (a + b + 1))
    (ma, va), (mb, vb) = mv(100, 1000), mv(120, 1000)
    approx = NormalDist().cdf((mb - ma) / math.sqrt(va + vb))
    assert abs(r["prob_b_beats_a"] - approx) < 0.01


def test_bayesian_is_reproducible():
    assert bayesian(10, 100, 15, 100, samples=2000, seed=7) == bayesian(10, 100, 15, 100, samples=2000, seed=7)


def test_posterior_curves_integrate_to_one():
    xs, (da, db) = posterior_curves(100, 1000, 120, 1000, points=2000)
    for d in (da, db):
        area = sum((d[i] + d[i + 1]) / 2 * (xs[i + 1] - xs[i]) for i in range(len(xs) - 1))
        assert abs(area - 1) < 0.01


def test_cli_exit_codes():
    assert main(["test", "--a", "100/1000", "--b", "120/1000"]) == 0
    assert main(["size", "--baseline", "0.1", "--mde", "0.1", "--daily", "1000"]) == 0
    assert main(["srm", "--a", "5000", "--b", "5200"]) == 0
    assert main(["srm", "--a", "4000", "--b", "6000"]) == 1
    assert main(["size", "--baseline", "2", "--mde", "0.1"]) == 2
    assert main(["test", "--a", "2000/1000", "--b", "1/10"]) == 2
