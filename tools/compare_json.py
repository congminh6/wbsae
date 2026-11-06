#!/usr/bin/env python3
"""Compare two JSON files of numbers with a relative tolerance (bit-exactness differs across BLAS / OS).

    python tools/compare_json.py a.json b.json --rtol 1e-10
"""
import argparse
import json
import math
import sys


def walk(a, b, path, rtol, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: missing in one file")
            else:
                walk(a[k], b[k], f"{path}/{k}", rtol, out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} vs {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", rtol, out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not (math.isclose(a, b, rel_tol=rtol, abs_tol=1e-300) or (math.isnan(a) and math.isnan(b))):
            out.append(f"{path}: {a!r} vs {b!r}")
    elif a != b:
        out.append(f"{path}: {a!r} vs {b!r}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--rtol", type=float, default=1e-10)
    o = ap.parse_args()
    with open(o.a) as fa, open(o.b) as fb:
        out = []
        walk(json.load(fa), json.load(fb), "", o.rtol, out)
    print("\n".join(out[:50]) if out else "identical within tolerance")
    return 1 if out else 0


if __name__ == "__main__":
    sys.exit(main())
