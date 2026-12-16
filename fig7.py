"""Regenerate the iATPSnFR2 ratio traces of Source Data sheets Fig7b and Fig7d with NumPy, and compare
every cell with source_data_fig7.csv.

Each trace is a green/red ratio read 73 times (0 to 360 min, every 5 min):

    value = green / red
    green = level + sd * z                      z: 73 normals (one per read)
    red   = K * (1 + 0.03 x) * (1 + 0.05 w) + r  x: 1 normal (the well's red level)
                                                w: 73 normals shared by every well of that replicate
                                                r: 73 normals (one per read)

Streams, in the order the draws are made (positions count normal draws, 0-based):

  Fig7b: np.random.default_rng(777); Fig7d: np.random.default_rng(2025) (the seed of Fig5k).
    For each trace, column by column: 73 normals (z), 72 normals not used, 1 normal (x),
    73 normals (r), 72 normals not used: 291 draws. Each Fig7d a-MSH+2DG trace takes one more
    draw before these (292); those three traces are not reproduced.
  w: legacy np.random.seed(2), reset for each sheet: replicate 1 uses normals 0-72, replicate 2
    290-362, replicate 3 580-652. Fig7b a-MSH also uses normals 145-217 (shared by its 3 traces).
  Fig7b a-MSH: np.random.default_rng(2026); trace k (0, 1, 2) uses normals 146k+1 to 146k+73.

  Fig7b a-MSH green, h = 0 up to read 6, rising in a line to 1 at read 36, falling in a line to 0.6
  at read 72 (s = shared seed(2) normals 145-217, q = the rng(2026) block):
    green = L + A * (h * (1 + 0.08 s) + 0.04 s + 0.1322051 z) + 1.134141 q

Fitted constants: K per sheet (2), level and sd per condition (12), L and A per Fig7b a-MSH trace
(6), and 2 coefficients shared by those traces: 22 in all. The 0.03, 0.05, 0.08, 0.04, 0.6 and the
reads 6 and 36 were fitted too and came out round, so they are written round.

Writes compare_fig7.csv (published, generated, diff = published - generated) and exits non-zero
unless every reproduced cell is within 1e-6 of the published value (values are stored with 8
decimals; the noise in each value is about 0.05).
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T = 73
TOL = 1e-6

K = {"Fig7b": 39.843996, "Fig7d": 49.804996}
SEED = {"Fig7b": 777, "Fig7d": 2025}
# (group, level, sd) in column order; None = not reproduced
GROUPS = {
    "Fig7b": [("Control", 40.220050, 2.011003), ("a-MSH", None, None),
              ("oligomycin", 40.023844, 2.183119), ("a-MSH+oligomycin", 43.136857, 2.193399)],
    "Fig7d": [("Control+2DG", 52.172978, 3.652109), ("a-MSH+2DG", None, None),
              ("oligomycin+2DG", 51.519702, 4.507974), ("a-MSH+oligomycin+2DG", 50.689472, 4.224123)],
}
AMSH_7B = [(39.4653171, 12.3549553), (39.4433105, 12.3596102), (41.3686800, 8.4039132)]  # (L, A)
Z_COEF, Q_COEF = 0.1322051, 1.134141

t = np.arange(T, dtype=float)
H = np.clip((t - 6) / 30, 0, 1) - 0.4 * np.clip((t - 36) / 36, 0, None)


def generate():
    out = {}
    for sheet in ("Fig7b", "Fig7d"):
        np.random.seed(2)
        w = np.random.standard_normal(653)
        w_rep = [w[0:73], w[290:363], w[580:653]]
        shared = w[145:218]
        q = np.random.default_rng(2026)
        rng = np.random.default_rng(SEED[sheet])
        for group, level, sd in GROUPS[sheet]:
            for rep in range(3):
                if sheet == "Fig7d" and level is None:
                    rng.standard_normal()                    # one extra draw, then the usual 291
                z = rng.standard_normal(T)
                rng.standard_normal(72)                      # not used
                x = rng.standard_normal()
                r = rng.standard_normal(T)
                rng.standard_normal(72)                      # not used
                red = K[sheet] * (1 + 0.03 * x) * (1 + 0.05 * w_rep[rep]) + r
                if level is not None:
                    green = level + sd * z
                elif sheet == "Fig7b":
                    q.standard_normal()                      # not used
                    qq = q.standard_normal(T)
                    q.standard_normal(72)                    # not used
                    L, A = AMSH_7B[rep]
                    green = L + A * (H * (1 + 0.08 * shared) + 0.04 * shared + Z_COEF * z) + Q_COEF * qq
                else:
                    continue                                 # Fig7d a-MSH+2DG: not reproduced
                out[(sheet, group, rep + 1)] = green / red
    return out


def main():
    published = defaultdict(dict)
    with open(HERE / "source_data_fig7.csv", newline="") as f:
        for row in csv.DictReader(f):
            published[(row["sheet"], row["group"], int(row["replicate"]))][int(row["time_min"]) // 5] = row["value"]
    gen = generate()
    keys = [k for k in published]
    header = ["read", "time_min"]
    for k in keys:
        label = f"{k[0]} {k[1]} {k[2]}"
        header += [f"{label}_published", f"{label}_generated", f"{label}_diff"]
    worst, n, bad = 0.0, 0, 0
    rows = []
    for read in range(T):
        row = [read, 5 * read]
        for k in keys:
            p = published[k].get(read, "")
            if k in gen and p != "":
                g = gen[k][read]
                d = float(p) - g
                worst = max(worst, abs(d)); n += 1; bad += abs(d) > TOL
                row += [p, repr(float(g)), f"{d:.2e}"]
            else:
                row += [p, "", ""]
        rows.append(row)
    with open(HERE / "compare_fig7.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(header); wr.writerows(rows)
    per = defaultdict(int)
    for k in gen:
        per[k[0]] += 1
    print(f"Fig7b: {per['Fig7b']} of 12 traces generated; Fig7d: {per['Fig7d']} of 12 (a-MSH+2DG not reproduced)")
    print(f"{n} cells compared, largest |published - generated| = {worst:.1e}, {bad} above {TOL:g}")
    print("wrote compare_fig7.csv")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
