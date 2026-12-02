#!/usr/bin/env python3
"""Task 06a preflight: numerical comparison of baseline vs optimized VTK outputs.

Compares every numeric token of each matching .vtk file pair, ignoring
whitespace layout. Reports per-file max abs difference and byte-identity.
Usage: compare_vtk_rerun.py <baseline_dir> <optimized_dir> <out_csv>
"""
import csv
import os
import sys


def numeric_tokens(path):
    toks = []
    with open(path, "r", errors="replace") as f:
        for line in f:
            for t in line.split():
                try:
                    toks.append(float(t))
                except ValueError:
                    pass  # header words, dataset keywords
    return toks


def main():
    base, opt, out = sys.argv[1], sys.argv[2], sys.argv[3]
    rows = []
    for ex in sorted(os.listdir(base)):
        bdir = os.path.join(base, ex, "vtk_output")
        odir = os.path.join(opt, ex, "vtk_output")
        if not os.path.isdir(bdir):
            continue
        for fn in sorted(os.listdir(bdir)):
            bp, op = os.path.join(bdir, fn), os.path.join(odir, fn)
            bb = open(bp, "rb").read() == open(op, "rb").read()
            tb, to = numeric_tokens(bp), numeric_tokens(op)
            if len(tb) != len(to):
                rows.append([ex, fn, len(tb), len(to), "", "TOKEN_COUNT_MISMATCH", bb])
                continue
            worst = 0.0
            for a, b in zip(tb, to):
                d = abs(a - b)
                if d > worst:
                    worst = d
            rows.append([ex, fn, len(tb), len(to), repr(worst), "OK" if worst == 0.0 else "DIFF", bb])
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["example", "vtk_file", "tokens_baseline", "tokens_optimized",
                    "max_abs_numeric_diff", "status", "byte_identical"])
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
