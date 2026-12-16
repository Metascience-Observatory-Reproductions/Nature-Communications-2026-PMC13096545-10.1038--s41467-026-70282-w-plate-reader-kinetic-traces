"""Regenerate the plate-reader kinetic traces of Source Data sheets Fig5a, Fig6c and Fig5k (and the
3 h bars of Fig5b and Fig6d) with NumPy, and compare every cell with source_data_kinetic_traces.csv.

The recipe, top to bottom, in the order the draws are made:

  Each trace is 73 reads (0 to 360 min, every 5 min). For each trace the program draws 73 normal
  numbers, makes the counts  floor(level + noise)  and stores  counts / first count - 1.
  After each trace it makes more draws that no published cell uses (74 normals and one integer in
  Fig5a and Fig6c; 72 normals in Fig5k).

  Fig5a: np.random.default_rng(42); Control x3 (SD 400), 6 traces not in the Source Data,
         a-MSH x3 (SD 300), si-STIM1#1+a-MSH x3 (SD 500), si-STIM1#2+a-MSH x3 (SD 500).
  Fig6c: np.random.default_rng(123); Control, a-MSH (SD 300), oligomycin, a-MSH+oligomycin (SD 400).
  Fig5k: np.random.default_rng(2025); a-MSH x3 (SD 300); then np.random.seed(1);
         a-MSH+BAPTA-AM x3 (SD 150). The divisor (first count) of each Fig5k trace is fitted.

  Levels: 6500 counts for every trace except a-MSH, which follows one line shared by both sheets:
  7000 at 0 min down to 1400 at 180 min, up to 2500 at 300 min, down to 2300 at 360 min.

Counted cells are those whose level is the shared one (6500 or the a-MSH line; 6000 and 3000 in
Fig5k). Cells that need a level fitted to their own column (steps) or to a single read (spikes),
listed in FITTED below, are generated too but not counted. Cells marked 'unexplained' are not
generated. Read 0 is 0 by construction and not counted.

Writes compare.csv (published, generated = exact ratio before rounding, diff = published - generated)
and exits non-zero unless every counted cell equals the published value as stored (10 characters).
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T = 73                     # reads 0..72, every 5 min
BASE = 6500.0              # resting level (counts) of every non-a-MSH trace in Fig5a / Fig6c
EXTRA_NORMALS = 74         # draws after each Fig5a / Fig6c trace that no cell uses ...
EXTRA_INTEGER = 73         # ... followed by one rng.integers(0, 73)
EXTRA_NORMALS_5K = 72      # draws after each Fig5k trace that no cell uses


def line(*knots):
    """Piecewise-linear level through (read, counts) knots, one np.linspace per segment."""
    out = np.full(T, np.nan)
    for (a, va), (b, vb) in zip(knots, knots[1:]):
        out[a:b + 1] = np.linspace(va, vb, b - a + 1)
    return out


AMSH = line((0, 7000.0), (36, 1400.0), (60, 2500.0), (72, 2300.0))   # shared a-MSH line
FLAT = np.full(T, BASE)

# Per-trace levels that are NOT the shared one. Each is fitted to its own column or read, so the
# cells they cover are not counted. (first read, last read, 'set' level | 'add' delta | 'unexplained')
FITTED = {
    ('Fig5a', 'Control', 2): [(3, 3, 'set', 5500)],
    ('Fig5a', 'Control', 3): [(36, 36, 'set', 5500)],
    ('Fig5a', 'a-MSH', 1): [(16, 16, 'add', 5000), (30, 30, 'unexplained', None)],
    ('Fig5a', 'a-MSH', 2): [(12, 12, 'add', 5000), (23, 23, 'unexplained', None)],
    ('Fig5a', 'a-MSH', 3): [(47, 47, 'add', 5000)],
    ('Fig5a', 'si-STIM1#1+a-MSH', 1): [(8, 72, 'set', 6000)],
    ('Fig5a', 'si-STIM1#1+a-MSH', 2): [(11, 72, 'set', 5500), (16, 16, 'set', 10500)],
    ('Fig5a', 'si-STIM1#1+a-MSH', 3): [(16, 35, 'set', 5500), (36, 69, 'set', 5000), (70, 72, 'set', 5500)],
    ('Fig5a', 'si-STIM1#2+a-MSH', 1): [(19, 44, 'set', 5000)],
    ('Fig6c', 'Control', 1): [(45, 45, 'set', 5500)],
    ('Fig6c', 'Control', 2): [(50, 50, 'set', 5500)],
    ('Fig6c', 'a-MSH', 1): [(15, 15, 'add', 5000), (27, 72, 'add', 500), (39, 39, 'unexplained', None)],
    ('Fig6c', 'a-MSH', 2): [(1, 1, 'add', -5000), (28, 28, 'add', 5000)],
    ('Fig6c', 'a-MSH', 3): [(21, 21, 'add', 5000)],
    ('Fig6c', 'oligomycin', 1): [(44, 44, 'set', 5500)],
    ('Fig6c', 'oligomycin', 3): [(33, 33, 'set', 5500)],
    ('Fig6c', 'a-MSH+oligomycin', 1): [(24, 68, 'set', 5800)],
    ('Fig6c', 'a-MSH+oligomycin', 2): [(17, 17, 'set', 5800), (25, 72, 'set', 5711)],
    ('Fig6c', 'a-MSH+oligomycin', 3): [(7, 72, 'set', 6200), (51, 51, 'set', 4200)],
}

# Fig5k: level known only on these reads; the divisor of each trace is fitted (one number per trace)
F0 = {('Fig5k', 'a-MSH', 1): 12520, ('Fig5k', 'a-MSH', 2): 10612, ('Fig5k', 'a-MSH', 3): 12082,
      ('Fig5k', 'a-MSH+BAPTA-AM', 1): 15137, ('Fig5k', 'a-MSH+BAPTA-AM', 2): 14096,
      ('Fig5k', 'a-MSH+BAPTA-AM', 3): 13869}


def window(level, first, last):
    out = np.full(T, np.nan)
    out[first:last + 1] = level
    return out


GEN, COUNTED, FITTED_CELLS = {}, set(), set()   # GEN[(sheet, group, replicate)] = 73 exact ratios


def trace(rng, key, sigma, base, extra, legacy=False):
    """Draw one trace: 73 normals, counts = floor(level + noise), then the unused draws."""
    noise = rng.normal(0, sigma, T)
    if legacy:
        rng.standard_normal(extra)
    else:
        rng.standard_normal(extra)
        if key[0] != 'Fig5k':
            rng.integers(0, EXTRA_INTEGER)
    if key[1] is None:                       # a trace the Source Data does not contain
        return
    level = base.copy()
    counted = ~np.isnan(level)
    for a, b, kind, v in FITTED.get(key, []):
        if kind == 'set':
            level[a:b + 1] = v
        elif kind == 'add':
            level[a:b + 1] += v
        else:
            level[a:b + 1] = np.nan
        counted[a:b + 1] = False
        FITTED_CELLS.update((key, r) for r in range(a, b + 1) if kind != 'unexplained')
    counts = np.floor(level + noise)
    first = F0.get(key, counts[0])
    GEN[key] = counts / first - 1
    COUNTED.update((key, r) for r in range(1, T) if counted[r])


# ---- Fig5a: Generator(PCG64), seed 42 ------------------------------------------------------------
rng = np.random.default_rng(42)
for rep in (1, 2, 3):
    trace(rng, ('Fig5a', 'Control', rep), 400, FLAT, EXTRA_NORMALS)
for _ in range(6):
    trace(rng, ('Fig5a', None, None), 400, FLAT, EXTRA_NORMALS)          # not in the Source Data
for rep in (1, 2, 3):
    trace(rng, ('Fig5a', 'a-MSH', rep), 300, AMSH, EXTRA_NORMALS)
for group in ('si-STIM1#1+a-MSH', 'si-STIM1#2+a-MSH'):
    for rep in (1, 2, 3):
        trace(rng, ('Fig5a', group, rep), 500, FLAT, EXTRA_NORMALS)

# ---- Fig6c: Generator(PCG64), seed 123 -----------------------------------------------------------
rng = np.random.default_rng(123)
for group, sigma, base in [('Control', 400, FLAT), ('a-MSH', 300, AMSH), ('oligomycin', 400, FLAT),
                           ('a-MSH+oligomycin', 400, FLAT)]:
    for rep in (1, 2, 3):
        trace(rng, ('Fig6c', group, rep), sigma, base, EXTRA_NORMALS)

# ---- Fig5k: Generator(PCG64), seed 2025, then legacy np.random.seed(1) ----------------------------
rng = np.random.default_rng(2025)
for rep in (1, 2, 3):
    trace(rng, ('Fig5k', 'a-MSH', rep), 300, window(6000.0, 6, 36), EXTRA_NORMALS_5K)   # reads 6-36
rs = np.random.RandomState(1)                                                          # = np.random.seed(1)
for rep in (1, 2, 3):
    trace(rs, ('Fig5k', 'a-MSH+BAPTA-AM', rep), 150, window(3000.0, 2, 72), EXTRA_NORMALS_5K, legacy=True)

# ---- Fig5b and Fig6d: the 180 min read (read 36) of Fig5a and Fig6c ------------------------------
for bar, src in (('Fig5b', 'Fig5a'), ('Fig6d', 'Fig6c')):
    for (sh, group, rep), v in list(GEN.items()):
        if sh == src:
            GEN[(bar, group, rep)] = np.full(T, np.nan)
            GEN[(bar, group, rep)][36] = v[36]


def stored(x):
    """The Source Data stores each ratio as shown in 10 characters (Excel 'General')."""
    if x == 0:
        return 0.0
    return round(x, 10 - len(str(int(abs(x)))) - (2 if x < 0 else 1))


# ---- compare --------------------------------------------------------------------------------------
pub, order = {}, []
for r in csv.DictReader(open(HERE / 'source_data_kinetic_traces.csv', newline='')):
    key = (r['sheet'], r['group'], int(r['replicate']))
    if key not in pub:
        pub[key] = [''] * T
        order.append(key)
    pub[key][int(r['time_min']) // 5] = r['value']


def name(key):
    return f'{key[0]} {key[1]} {key[2]}'


def main():
    header = ['read', 'time_min']
    for key in order:
        header += [f'{name(key)}_published', f'{name(key)}_generated', f'{name(key)}_diff']
    tally = {'counted': [0, 0], 'fitted': [0, 0], 'derived': [0, 0]}
    bad = []
    rows = []
    for t in range(T):
        row = [t, 5 * t]
        for key in order:
            p = pub[key][t]
            g = GEN.get(key, np.full(T, np.nan))[t]
            if p == '' or np.isnan(g):
                row += [p, '', '']
                continue
            d = float(p) - float(g)
            row += [p, repr(float(g)), '0' if d == 0 else f'{d:.2e}']
            same = float(p) == stored(float(g))
            src = {'Fig5b': 'Fig5a', 'Fig6d': 'Fig6c'}.get(key[0])
            kind = ('derived' if src else 'counted' if (key, t) in COUNTED
                    else 'fitted' if (key, t) in FITTED_CELLS else None)
            if kind:
                tally[kind][0] += same
                tally[kind][1] += 1
                if kind == 'counted' and not same:
                    bad.append((name(key), t, p, g))
        rows.append(row)
    with open(HERE / 'compare.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    for b in bad[:20]:
        print('MISMATCH', b)
    print(f"Not counted: {tally['fitted'][0]} of {tally['fitted'][1]} cells whose level was fitted to their "
          f"column or read (steps, single-read spikes) also equal the published value.")
    print(f"Derived: {tally['derived'][0]} of {tally['derived'][1]} Fig5b / Fig6d bars equal the generated "
          f"180 min read.")
    print(f"{tally['counted'][0]} of {tally['counted'][1]} counted cells (Fig5a, Fig6c, Fig5k) equal the "
          f"published value as stored.")
    return 0 if not bad and tally['counted'][0] == tally['counted'][1] else 1


if __name__ == '__main__':
    sys.exit(main())
