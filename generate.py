import csv
import numpy as np

READS = 73                  # one read every 5 min, 0 to 360 min
counts = {}                 # (sheet, group, replicate) -> 73 whole-number counts

# Levels. Every trace rests at 6500 counts, except a-MSH, which follows one line:
# 7000 at read 0 down to 1400 at read 36 (180 min), up to 2500 at read 60 (300 min),
# down to 2300 at read 72 (360 min).
FLAT = np.full(READS, 6500.0)
AMSH = np.concatenate([np.linspace(7000, 1400, 37),
                       np.linspace(1400, 2500, 25)[1:],
                       np.linspace(2500, 2300, 13)[1:]])

# Fig5a: NumPy default_rng(42). After each trace, 74 normals and 1 integer are drawn and not used.
rng = np.random.default_rng(42)
for rep in (1, 2, 3):                                     # Fig5a Control, SD 400
    counts[("Fig5a", "Control", rep)] = np.floor(FLAT + rng.normal(0, 400, READS))
    rng.standard_normal(74)
    rng.integers(0, 73)
for skipped in range(6):                                  # 6 traces not in the Source Data
    rng.normal(0, 400, READS)
    rng.standard_normal(74)
    rng.integers(0, 73)
for rep in (1, 2, 3):                                     # Fig5a a-MSH, SD 300
    counts[("Fig5a", "a-MSH", rep)] = np.floor(AMSH + rng.normal(0, 300, READS))
    rng.standard_normal(74)
    rng.integers(0, 73)
for group in ("si-STIM1#1+a-MSH", "si-STIM1#2+a-MSH"):   # Fig5a siRNA groups, SD 500
    for rep in (1, 2, 3):
        counts[("Fig5a", group, rep)] = np.floor(FLAT + rng.normal(0, 500, READS))
        rng.standard_normal(74)
        rng.integers(0, 73)

# Fig6c: NumPy default_rng(123), the same rules
rng = np.random.default_rng(123)
for group, sd, level in [("Control", 400, FLAT), ("a-MSH", 300, AMSH),
                         ("oligomycin", 400, FLAT), ("a-MSH+oligomycin", 400, FLAT)]:
    for rep in (1, 2, 3):
        counts[("Fig6c", group, rep)] = np.floor(level + rng.normal(0, sd, READS))
        rng.standard_normal(74)
        rng.integers(0, 73)

# Fig5k a-MSH: NumPy default_rng(2025), SD 300, level 6000 on reads 6-36 only
# (the level of the other reads was not found). After each trace, 72 normals are not used.
rng = np.random.default_rng(2025)
level = np.full(READS, np.nan)
level[6:37] = 6000.0
for rep in (1, 2, 3):
    counts[("Fig5k", "a-MSH", rep)] = np.floor(level + rng.normal(0, 300, READS))
    rng.standard_normal(72)

# Fig5k a-MSH+BAPTA-AM: legacy np.random.seed(1), SD 150, level 3000 on reads 2-72
np.random.seed(1)
level = np.full(READS, np.nan)
level[2:73] = 3000.0
for rep in (1, 2, 3):
    counts[("Fig5k", "a-MSH+BAPTA-AM", rep)] = np.floor(level + np.random.normal(0, 150, READS))
    np.random.standard_normal(72)

# Steps and one-read spikes: (first read, last read, change in counts). The new levels are
# fitted to these cells, so they are not counted. None marks a read whose level was not found.
CHANGES = {
    ("Fig5a", "Control", 2): [(3, 3, -1000)],
    ("Fig5a", "Control", 3): [(36, 36, -1000)],
    ("Fig5a", "a-MSH", 1): [(16, 16, 5000), (30, 30, None)],
    ("Fig5a", "a-MSH", 2): [(12, 12, 5000), (23, 23, None)],
    ("Fig5a", "a-MSH", 3): [(47, 47, 5000)],
    ("Fig5a", "si-STIM1#1+a-MSH", 1): [(8, 72, -500)],
    ("Fig5a", "si-STIM1#1+a-MSH", 2): [(11, 72, -1000), (16, 16, 5000)],
    ("Fig5a", "si-STIM1#1+a-MSH", 3): [(16, 35, -1000), (36, 69, -1500), (70, 72, -1000)],
    ("Fig5a", "si-STIM1#2+a-MSH", 1): [(19, 44, -1500)],
    ("Fig6c", "Control", 1): [(45, 45, -1000)],
    ("Fig6c", "Control", 2): [(50, 50, -1000)],
    ("Fig6c", "a-MSH", 1): [(15, 15, 5000), (27, 72, 500), (39, 39, None)],
    ("Fig6c", "a-MSH", 2): [(1, 1, -5000), (28, 28, 5000)],
    ("Fig6c", "a-MSH", 3): [(21, 21, 5000)],
    ("Fig6c", "oligomycin", 1): [(44, 44, -1000)],
    ("Fig6c", "oligomycin", 3): [(33, 33, -1000)],
    ("Fig6c", "a-MSH+oligomycin", 1): [(24, 68, -700)],
    ("Fig6c", "a-MSH+oligomycin", 2): [(17, 17, -700), (25, 72, -789)],
    ("Fig6c", "a-MSH+oligomycin", 3): [(7, 72, -300), (51, 51, -2000)],
}
for key, changes in CHANGES.items():
    for first, last, change in changes:
        if change is None:
            counts[key][first:last + 1] = np.nan
        else:
            counts[key][first:last + 1] += change

# Stored value = count / first count - 1, as Excel shows it in 10 characters.
# Fig5k: the first count (divisor) of each trace is fitted, one number per trace.
DIVISOR = {("Fig5k", "a-MSH", 1): 12520, ("Fig5k", "a-MSH", 2): 10612,
           ("Fig5k", "a-MSH", 3): 12082, ("Fig5k", "a-MSH+BAPTA-AM", 1): 15137,
           ("Fig5k", "a-MSH+BAPTA-AM", 2): 14096, ("Fig5k", "a-MSH+BAPTA-AM", 3): 13869}
rows = []
for key, c in counts.items():
    divisor = DIVISOR.get(key, c[0])
    for read in range(READS):
        if not np.isnan(c[read]):
            ratio = c[read] / divisor - 1
            rows.append([key[0], key[1], key[2], 5 * read, round(ratio, 8 if ratio > 0 else 7)])

# Fig5b and Fig6d bars: the 180 min read of Fig5a and Fig6c
for bar, sheet in (("Fig5b", "Fig5a"), ("Fig6d", "Fig6c")):
    for row in list(rows):
        if row[0] == sheet and row[3] == 180:
            rows.append([bar, row[1], row[2], 180, row[4]])

with open("generated_traces.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["sheet", "group", "replicate", "time_min", "value"])
    writer.writerows(rows)
