import argparse
import json
import sys

from .core import (analyze_test, format_size, format_srm, format_test, sample_size, srm_check)


def _pair(text):
    try:
        conv, n = text.split("/")
        return int(conv.replace(",", "")), int(n.replace(",", ""))
    except ValueError:
        raise argparse.ArgumentTypeError("expected CONVERSIONS/VISITORS, for example 120/1000")


def main(argv=None):
    p = argparse.ArgumentParser(prog="abtestkit", description="A/B test toolkit: significance, Bayesian odds, sample size, SRM.")
    sub = p.add_subparsers(dest="cmd", required=True)

    t = sub.add_parser("test", help="analyse a finished experiment")
    t.add_argument("--a", required=True, type=_pair, metavar="CONV/N", help="control, e.g. 100/1000")
    t.add_argument("--b", required=True, type=_pair, metavar="CONV/N", help="variant, e.g. 120/1000")
    t.add_argument("--alpha", type=float, default=0.05)
    t.add_argument("--ratio", type=float, default=0.5, help="intended share of traffic for A (default 0.5)")
    t.add_argument("--json", action="store_true")

    s = sub.add_parser("size", help="how many visitors do I need?")
    s.add_argument("--baseline", type=float, required=True, help="current conversion rate, e.g. 0.10")
    s.add_argument("--mde", type=float, required=True, help="smallest effect worth detecting, e.g. 0.02")
    s.add_argument("--absolute", action="store_true", help="treat --mde as percentage points instead of relative lift")
    s.add_argument("--alpha", type=float, default=0.05)
    s.add_argument("--power", type=float, default=0.8)
    s.add_argument("--daily", type=int, help="daily visitors, to estimate duration")
    s.add_argument("--json", action="store_true")

    r = sub.add_parser("srm", help="check the traffic split for a sample ratio mismatch")
    r.add_argument("--a", required=True, type=int, help="visitors in A")
    r.add_argument("--b", required=True, type=int, help="visitors in B")
    r.add_argument("--ratio", type=float, default=0.5)
    r.add_argument("--json", action="store_true")

    a = p.parse_args(argv)
    try:
        if a.cmd == "test":
            res = analyze_test(*a.a, *a.b, alpha=a.alpha, ratio=a.ratio)
            print(json.dumps(res, indent=2) if a.json else format_test(res))
            return 0
        if a.cmd == "size":
            res = sample_size(a.baseline, a.mde, a.alpha, a.power, relative=not a.absolute)
            print(json.dumps(res, indent=2) if a.json else format_size(res, a.daily))
            return 0
        res = srm_check(a.a, a.b, a.ratio)
        print(json.dumps(res, indent=2) if a.json else format_srm(res))
        return 1 if res["mismatch"] else 0  # non-zero exit lets you use it in data pipelines
    except ValueError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
