# Figure 7: the green/red ratio traces

Every trace in Figs. 5 and 6 is followed by draws that no cell uses: 72 normals in Fig5k, and 74 normals plus one integer in Fig5a and Fig6c. Sheets `Fig7b` and `Fig7d` (iATPSnFR2, "Red and Green", Fig. 7 legend) show what such series look like when they are used. `python fig7.py` regenerates them and writes `compare_fig7.csv`.

## Recipe

Each value is `green / red`, read 73 times (0 to 360 min, every 5 min):

```
green = level + sd * z                       z: 73 normals
red   = K * (1 + 0.03 x) * (1 + 0.05 w) + r  x: 1 normal; w: 73 normals per replicate; r: 73 normals
```

| Stream | What it supplies |
|---|---|
| `default_rng(777)` (Fig7b), `default_rng(2025)` (Fig7d) | Per trace, column by column, 291 normals: z (73), 72 not used, x (1), r (73), 72 not used. Each Fig7d α-MSH+2DG trace takes one more draw first. |
| legacy `np.random.seed(2)`, reset for each sheet | w: normals 0–72 (replicate 1), 290–362 (replicate 2), 580–652 (replicate 3). Normals 145–217 are shared by the three Fig7b α-MSH traces. |
| `default_rng(2026)` | Fig7b α-MSH trace k (0–2): normals 146k+1 to 146k+73, added to green. |

Fig7b α-MSH green follows a line h: 0 up to read 6 (30 min), rising to 1 at read 36 (180 min), then falling to 0.6 at read 72. Each trace has its own level L and amplitude A:

`green = L + A * (h * (1 + 0.08 s) + 0.04 s + 0.1322051 z) + 1.134141 q`

Here s is seed(2) normals 145–217 and q is the rng(2026) block.

## Result

- 21 of 24 traces reproduce: 1,533 cells, with 22 fitted constants.
  - K per sheet: 39.843996 and 49.804996.
  - Level and sd for each of 6 conditions.
  - L and A for each Fig7b α-MSH trace.
  - Two shared α-MSH coefficients.
- The largest difference is 4.9×10⁻⁷ against noise of about 0.05 per value. The cause of this last 10⁻⁷ was not found: values are stored with 8 decimals, and float32 storage does not explain it.
- The round constants (0.03, 0.05, 0.08, 0.04, 0.6, reads 6 and 36) were fitted and came out round to 6 or more digits.
- Within each condition the three replicates share level and sd. Each trace's ratio level is set only by its own red draw x.

## What this says about the unused draws

- A green series and a Fig5k trace have the same shape: 73 used normals, then 72 not used.
- The red series and each rng(2026) block have one extra normal before the 73.
- The seed(2) stream is laid out in the same 145-draw series.
- Fig7d's first green series is exactly the Fig5k α-MSH 1 noise (`default_rng(2025)`, normals 0–72).
- Taken together, the author's routine appears to draw 73 + 72 normals for each series, sometimes plus one scalar, and to leave the 72 unused. 72 is the number of gaps between 73 reads. A random walk built from them (`cumsum`) does not appear in the Fig7b values at the 10⁻⁷ level.
- The integer after each Fig5a and Fig6c trace has no counterpart here.

## Not matched

- **Fig7d α-MSH+2DG.** Its three traces' blocks start at normals 874, 1166 and 1458, and they follow the shared seed(2) normals 145–217. But its level has large swings that the Fig7b line does not fit.
- **Fig7g.** It follows the seed(2) red-channel factor of each replicate (r up to 0.75). Its other draws were not found in `default_rng` seeds 0–29,999 or legacy seeds 0–9,999.
- **Fig7i and FigSup2a.** No stream found.
- **Fig8c.** +α-MSH+MFI8 2 correlates with the seed-123 noise of Fig6c oligomycin 2 (r = 0.89), and replicates 1 and 3 more weakly (0.58, 0.43). A two-term search over the seed-42 and seed-123 blocks did not make it exact.
