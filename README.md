# Reproducing data in "STIM1-Mitofusin2 interactions tether mitochondria and melanosome contacts that promote melanosome maturation" with a random number generator

**Summary**

- **1,603 independent values** in the paper's Source Data workbook are reproduced exactly: plate-reader kinetic traces in sheets `Fig5a`, `Fig6c` and `Fig5k`, to every stored decimal.
- Recipe: a round level plus NumPy normal noise (`default_rng(42)`, `default_rng(123)`, `default_rng(2025)`, `np.random.seed(1)`), rounded down to a whole count, divided by the trace's first count, minus 1.
- The paper presents the traces as measurements: "MELOPS fluorescence was monitored kinetically at 5-min intervals using a plate reader" (Fig. 5 and 6 legends). It does not say any values were simulated.
- The 3 h bars in `Fig5b` and `Fig6d` copy the generated 180 min read, and the Tukey tests printed beside them recompute exactly.
- Another **1,533 values** in sheets `Fig7b` and `Fig7d` (iATPSnFR2 green/red ratio traces) reproduce to within 5×10⁻⁷ with `fig7.py`, using the draws that the Fig5k recipe leaves unused. They are not in the count above.

## Recipe in plain words

In Python with NumPy, run `rng = np.random.default_rng(42)` and `noise = rng.normal(0, 400, 73)`. Add 6,500, round each number down, divide by the first one and subtract 1: the result is the Fig5a Control 1 trace (column A), to every printed digit. Later traces continue the same stream, with 74 unused normals and one unused integer between traces. 1,603 independent values, 25 fitted constants.

## Paper

Isshin Shiiba, Yuto Ishikawa, Hijiri Oshio, Naoki Ito, Fuya Yamaguchi, Shun Nagashima, Hideya Ando, Keitaro Umezawa, Yuri Miura, Yuhei Araiso, Koki Nakamura, Yusuke Hirabayashi, Ryoko Inatome and Shigeru Yanagi. "STIM1-Mitofusin2 interactions tether mitochondria and melanosome contacts that promote melanosome maturation." *Nature Communications* 17, 3593 (2026). DOI: [10.1038/s41467-026-70282-w](https://doi.org/10.1038/s41467-026-70282-w). Europe PMC: [PMC13096545](https://europepmc.org/article/PMC/PMC13096545).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article ([doi.org/10.1038/s41467-026-70282-w](https://doi.org/10.1038/s41467-026-70282-w)) and download its "Source data" file under Supplementary information ([41467_2026_70282_MOESM5_ESM.zip](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70282-w/MediaObjects/41467_2026_70282_MOESM5_ESM.zip)); it holds the workbook `Source_data.xlsx`. The values are in these sheets (row 2 is 0 min, and each row below is 5 min later, down to row 74 at 360 min):
   - sheet `Fig5a`, columns A–L (Control, α-MSH, si-STIM1#1+α-MSH, si-STIM1#2+α-MSH, three replicates each), cells A3:L74;
   - sheet `Fig6c`, columns B–M (Control, α-MSH, oligomycin, α-MSH+oligomycin), cells B3:M74;
   - sheet `Fig5k`, columns E–G (α-MSH), cells E8:G38, and columns H–J (α-MSH+BAPTA-AM), cells H4:J74;
   - sheets `Fig5b` and `Fig6d`, cells A2:D4 (the 3 h bars).

   `source_data_kinetic_traces.csv` in this repository is a transcription of those sheets (plus `Fig8c` and the `Fig5k` Control columns, which are not reproduced), one row per cell with its sheet and cell name, so you can check it against the original. `source_data_tukey.csv` transcribes the Tukey tables printed in `Fig5b` and `Fig6d`.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Nature-Communications-2026-PMC13096545-10.1038--s41467-026-70282-w-plate-reader-kinetic-traces.git
   cd Nature-Communications-2026-PMC13096545-10.1038--s41467-026-70282-w-plate-reader-kinetic-traces
   ```
3. **Install.** You need Python 3. Then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's `Generator` with the default PCG64 bit generator (`np.random.default_rng`) and, for one block, NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed between NumPy versions. `checks.py` also needs SciPy.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Not counted: 428 of 428 cells whose level was fitted to their column or read (steps, single-read spikes) also equal the published value.
   Derived: 24 of 24 Fig5b / Fig6d bars equal the generated 180 min read.
   1603 of 1603 counted cells (Fig5a, Fig6c, Fig5k) equal the published value as stored.
   ```
   Success is the last line `1603 of 1603 counted cells ... equal the published value as stored.` and exit status 0. It writes `compare.csv`, with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste this into a Python session with NumPy:
   ```python
   import numpy as np
   rng = np.random.default_rng(42)              # Fig5a, Control replicate 1
   noise = rng.normal(0, 400, 73)               # 73 reads, SD 400
   counts = np.floor(6500 + noise)              # level 6500, rounded down
   ratio = counts / counts[0] - 1               # stored value: count / first count - 1
   for read in range(1, 6):
       print(5 * read, "min:", round(ratio[read], 8 if ratio[read] > 0 else 7))
   ```
   It prints:
   ```
   5 min: -0.0811056
   10 min: 0.02703519
   15 min: 0.03851382
   20 min: -0.1362332
   25 min: -0.0969642
   ```
   These equal the published cells of sheet `Fig5a`, column A (Control, replicate 1):

   | Printed | Published cell |
   |---|---|
   | 5 min: -0.0811056 | `Fig5a` A3 = -0.0811056 |
   | 10 min: 0.02703519 | `Fig5a` A4 = 0.02703519 |
   | 15 min: 0.03851382 | `Fig5a` A5 = 0.03851382 |
   | 20 min: -0.1362332 | `Fig5a` A6 = -0.1362332 |
   | 25 min: -0.0969642 | `Fig5a` A7 = -0.0969642 |

## Dataset

The kinetic sheets have three replicate columns per condition and one row per read, every 5 min from 0 to 360 min. Each value is a reading divided by the trace's first reading, minus 1, so row 2 is 0 throughout. What the paper says they are:

- Fig. 5 legend, a,b: "Cells were then stimulated with or without α-MSH, and MELOPS fluorescence was monitored kinetically at 5-min intervals using a plate reader. Data are presented as mean ± s.e.m. (n = 3). Figure 5b shows quantification of the data shown in Fig. 5a after 3 h of α-MSH stimulation."
- Fig. 5 legend, j,k: "RCaMP fluorescence was monitored kinetically at 5-min intervals using a plate reader."
- Fig. 6 legend, c,d: "MELOPS fluorescence was monitored kinetically at 5-min intervals using a plate reader."
- Methods, "Kinetic fluorescent probe measurements": "Fluorescence signals were monitored using a Synergy HTX multimode reader (BioTek)."
- Data availability: "Source data underlying all figures are provided with this paper."

## Finding

The program draws the traces in sheet column order. The part shown makes the whole-number counts; the rest of `generate.py` applies the fitted steps and spikes, divides by the first count and writes `generated_traces.csv`. All 2,079 values it writes equal the published cells (1,603 counted, 428 with a fitted level, 24 read-0 zeros, 24 bars).

```python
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
# first 59 of 113 lines; the full program is generate.py
```

- **Distributions.** Each trace is `floor(level + normal(0, SD))`, 73 reads; SD 150 to 500 by group.
- **Levels.** 6,500 counts, except α-MSH: one line shared by Fig5a and Fig6c, 7,000 at 0 min, 1,400 at 180 min, 2,500 at 300 min, 2,300 at 360 min. Fig5k: 6,000 (α-MSH, 30–180 min) and 3,000 (α-MSH+BAPTA-AM, 10–360 min).
- **Steps and spikes.** Some traces step to another level from a given read, or have one read 5,000 counts higher. They reproduce, but their levels are fitted, so they are not counted.
- **Stream positions.** After each Fig5a or Fig6c trace, 74 normals and one `rng.integers(0, 73)` go unused; after each Fig5k trace, 72 normals. Fig5a draws six traces that are not in the Source Data between Control and α-MSH.
- **Derived values.** Stored value = `count / first count − 1` from the unrounded whole counts, kept to 10 characters. The Fig5b and Fig6d bars copy the stored 180 min value. The six Fig5k divisors are fitted.
- **Disclosure.** The paper does not say the values were simulated.

To run and check it, see "How to reproduce".

## Published vs generated values

Generated values rounded as stored. Six of the 30 reproduced traces, first and last reads; every cell is in `compare.csv`.

<table>
<tr><th rowspan="2">time (min)</th><th colspan="2">Fig5a Control 1</th><th colspan="2">Fig5a a-MSH 1</th><th colspan="2">Fig5a si-STIM1#2+a-MSH 2</th><th colspan="2">Fig6c Control 3</th><th colspan="2">Fig6c a-MSH 2</th><th colspan="2">Fig5k a-MSH+BAPTA-AM 1</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>5</td><td>-0.0811056</td><td>-0.0811056</td><td>0.01508187</td><td>0.01508187</td><td>-0.1762768</td><td>-0.1762768</td><td>-0.0233202</td><td>-0.0233202</td><td>-0.7052574</td><td>-0.7052574</td><td>-0.4535905</td><td>–</td></tr>
<tr><td>10</td><td>0.02703519</td><td>0.02703519</td><td>-0.1202241</td><td>-0.1202241</td><td>-0.131933</td><td>-0.131933</td><td>-0.0737502</td><td>-0.0737502</td><td>-0.0582947</td><td>-0.0582947</td><td>-0.8070952</td><td>-0.8070952</td></tr>
<tr><td>15</td><td>0.03851382</td><td>0.03851382</td><td>-0.1080149</td><td>-0.1080149</td><td>-0.0746842</td><td>-0.0746842</td><td>-0.0188019</td><td>-0.0188019</td><td>-0.1262599</td><td>-0.1262599</td><td>-0.8124463</td><td>-0.8124463</td></tr>
<tr><td colspan="13">20–175 min in compare.csv</td></tr>
<tr><td>180</td><td>-0.0252228</td><td>-0.0252228</td><td>-0.815283</td><td>-0.815283</td><td>-0.1379736</td><td>-0.1379736</td><td>-0.1671768</td><td>-0.1671768</td><td>-0.8609371</td><td>-0.8609371</td><td>-0.8129088</td><td>-0.8129088</td></tr>
<tr><td colspan="13">185–350 min in compare.csv</td></tr>
<tr><td>355</td><td>-0.0868449</td><td>-0.0868449</td><td>-0.7280954</td><td>-0.7280954</td><td>-0.0372048</td><td>-0.0372048</td><td>0.0110771</td><td>0.0110771</td><td>-0.7205121</td><td>-0.7205121</td><td>-0.8068309</td><td>-0.8068309</td></tr>
<tr><td>360</td><td>-0.0738559</td><td>-0.0738559</td><td>-0.6187877</td><td>-0.6187877</td><td>-0.1776496</td><td>-0.1776496</td><td>-0.0325026</td><td>-0.0325026</td><td>-0.764097</td><td>-0.764097</td><td>-0.8002246</td><td>-0.8002246</td></tr>
</table>

The Fig5k α-MSH+BAPTA-AM read at 5 min is not reproduced ("Not explained").

## Figures 5 and 6 compared with the source data

Marks read from the PDF's vector paths (axes calibrated on its ticks), each paired with the file's value, mean or s.e.m. (`make_overlays.py`, `figure_comparison.csv`). Tolerance ±0.002 ΔF/F₀ (0.1 pt).

| Panel | Plotted marks | Agree within ±0.002 | Largest difference |
|---|---|---|---|
| Fig. 5a | 292 line vertices (means), 288 s.e.m. bars | 292 of 292, 288 of 288 | 0.0011 |
| Fig. 5b | 12 dots, 4 bars, 4 s.e.m. bars | 12 of 12, 4 of 4, 4 of 4 | 0.0006 |
| Fig. 5k | 219 line vertices, 215 s.e.m. bars | 219 of 219, 216 of 216 | 0.0016 |
| Fig. 6c | 292 line vertices, 288 s.e.m. bars | 292 of 292, 288 of 288 | 0.0012 |
| Fig. 6d | 12 dots, 4 bars, 4 s.e.m. bars | 12 of 12, 4 of 4, 4 of 4 | 0.0013 |

- All five panels plot the file's values, unreproduced cells included (Fig5k Control, three single reads).
- Fig. 5k draws no error bar at α-MSH/BAPTA-AM 215 min (file s.e.m. 0.0003), counted as agreeing.
- On average, marks sit 0.0006–0.0008 (0.04 pt) below the file values.

## Figure overlays

The article's licence (CC BY-NC-ND 4.0) does not allow sharing adapted material, so the overlays on the published panels stay in the local `sources/` folder, and the images below replot the source-data values with the positions measured from the panels. Lines and bars are the Source Data (mean ± s.e.m.; black dashes are single values); open circles, red crosses and red dashes are the line vertices, dots, bar ends and error-bar ends measured in the PDF.

![Fig. 5a: Source Data replotted, with the line vertices measured on the published panel](overlays/figure_5a_replot.png)

Positions measured from Fig. 5a of Shiiba et al. 2026 (CC BY-NC-ND 4.0), drawn over the Source_data.xlsx values.

![Fig. 5b: Source Data replotted, with the dots and bars measured on the published panel](overlays/figure_5b_replot.png)

Positions measured from Fig. 5b of Shiiba et al. 2026 (CC BY-NC-ND 4.0), drawn over the Source_data.xlsx values.

![Fig. 5k: Source Data replotted, with the line vertices measured on the published panel](overlays/figure_5k_replot.png)

Positions measured from Fig. 5k of Shiiba et al. 2026 (CC BY-NC-ND 4.0), drawn over the Source_data.xlsx values.

![Fig. 6c: Source Data replotted, with the line vertices measured on the published panel](overlays/figure_6c_replot.png)

Positions measured from Fig. 6c of Shiiba et al. 2026 (CC BY-NC-ND 4.0), drawn over the Source_data.xlsx values.

![Fig. 6d: Source Data replotted, with the dots and bars measured on the published panel](overlays/figure_6d_replot.png)

Positions measured from Fig. 6d of Shiiba et al. 2026 (CC BY-NC-ND 4.0), drawn over the Source_data.xlsx values.

## Counted and not counted

From `claims.csv` and `chance.json`; a sheet's shared constants are charged to its first group.

|Group|Kind|Cells|Fitted constants|Note|
|---|---|---|---|---|
|Fig5a Control 1 and 2 reads 1-2|Screen's match|4|0|level 6500|
|Fig5a Control 1 reads 3-72|Screen's match|70|12|level 6500; constants for the whole seed-42 sheet: level 6500; SDs 400, 300, 500; 74 normals + 1 integer after each trace; a-MSH line 7000/1400/2500/2300 with knots at reads 36 and 60|
|Fig5a Control 2 reads 4-72|Screen's match|69|0|level 6500|
|Fig5a Control 3 reads 1-35|Screen's match|35|0|level 6500|
|Fig5a Control 3 reads 37-72|Screen's match|36|0|level 6500|
|Fig5a a-MSH 1 reads 1-15|Screen's match|15|0|a-MSH line; after 6 traces the Source Data does not contain|
|Fig5a a-MSH 1 reads 17-29|Screen's match|13|0|a-MSH line|
|Fig5a a-MSH 1 reads 31-72|Screen's match|42|0|a-MSH line|
|Fig5a a-MSH 2 reads 1-11|Screen's match|11|0|a-MSH line|
|Fig5a a-MSH 2 reads 13-22|Screen's match|10|0|a-MSH line|
|Fig5a a-MSH 2 reads 24-72|Screen's match|49|0|a-MSH line|
|Fig5a a-MSH 3 reads 1-46|Screen's match|46|0|a-MSH line|
|Fig5a a-MSH 3 reads 48-72|Screen's match|25|0|a-MSH line|
|Fig5a si-STIM1#1+a-MSH 1 reads 1-7|Screen's match|7|0|level 6500|
|Fig5a si-STIM1#1+a-MSH 2 reads 1-10|Screen's match|10|0|level 6500|
|Fig5a si-STIM1#1+a-MSH 3 reads 1-15|Screen's match|15|0|level 6500|
|Fig5a si-STIM1#2+a-MSH 1 reads 1-18|Screen's match|18|0|level 6500|
|Fig5a si-STIM1#2+a-MSH 1 reads 45-72|Screen's match|28|0|level 6500|
|Fig5a si-STIM1#2+a-MSH 2 reads 1-72|Screen's match|72|0|level 6500|
|Fig5a si-STIM1#2+a-MSH 3 reads 1-72|Screen's match|72|0|level 6500|
|Fig5k a-MSH 1 reads 6-36|Screen's match|31|6|level 6000; divisors 12520, 10612, 12082; level 6000; SD 300; 72 normals after each trace|
|Fig5k a-MSH 2 reads 6-36|Screen's match|31|0|level 6000|
|Fig5k a-MSH 3 reads 6-36|Screen's match|31|0|level 6000|
|Fig5k a-MSH+BAPTA-AM 1 reads 2-72|Screen's match|71|5|level 3000; divisors 15137, 14096, 13869; level 3000; SD 150|
|Fig5k a-MSH+BAPTA-AM 2 reads 2-72|Screen's match|71|0|level 3000|
|Fig5k a-MSH+BAPTA-AM 3 reads 2-72|Screen's match|71|0|level 3000|
|Fig6c Control 1 reads 1-44|Screen's match|44|2|level 6500; SDs 400 and 300 (level 6500, a-MSH line and unused-draw rule shared with Fig5a)|
|Fig6c Control 1 reads 46-72|Screen's match|27|0|level 6500|
|Fig6c Control 2 reads 1-49|Screen's match|49|0|level 6500|
|Fig6c Control 2 reads 51-72|Screen's match|22|0|level 6500|
|Fig6c Control 3 reads 1-72|Screen's match|72|0|level 6500|
|Fig6c a-MSH 1 reads 1-14|Screen's match|14|0|a-MSH line|
|Fig6c a-MSH 1 reads 16-26|Screen's match|11|0|a-MSH line|
|Fig6c a-MSH 2 reads 2-27|Screen's match|26|0|a-MSH line|
|Fig6c a-MSH 2 reads 29-72|Screen's match|44|0|a-MSH line|
|Fig6c a-MSH 3 reads 1-20|Screen's match|20|0|a-MSH line|
|Fig6c a-MSH 3 reads 22-72|Screen's match|51|0|a-MSH line|
|Fig6c oligomycin 1 reads 1-43|Screen's match|43|0|level 6500|
|Fig6c oligomycin 1 reads 45-72|Screen's match|28|0|level 6500|
|Fig6c oligomycin 2 reads 1-72|Screen's match|72|0|level 6500|
|Fig6c oligomycin 3 reads 1-32|Screen's match|32|0|level 6500|
|Fig6c oligomycin 3 reads 34-72|Screen's match|39|0|level 6500|
|Fig6c a-MSH+oligomycin 1 reads 1-23|Screen's match|23|0|level 6500|
|Fig6c a-MSH+oligomycin 1 reads 69-72|Screen's match|4|0|level 6500|
|Fig6c a-MSH+oligomycin 2 reads 1-16|Screen's match|16|0|level 6500|
|Fig6c a-MSH+oligomycin 2 reads 18-24|Screen's match|7|0|level 6500|
|Fig6c a-MSH+oligomycin 3 reads 1-6|Screen's match|6|0|level 6500|
|Fig5b bars|Derived|12|–|copies of the 180 min read (read 36) of Fig5a; some copy not-counted cells|
|Fig6d bars|Derived|12|–|copies of the 180 min read (read 36) of Fig6c; some copy not-counted cells|
|read 0 of every trace|Not counted|42|–|0 by construction (count / first count - 1)|
|Fig5a Control 2 reads 3-3 (level 5500)|Not counted|1|–|spike; level fitted|
|Fig5a Control 3 reads 36-36 (level 5500)|Not counted|1|–|spike; level fitted|
|Fig5a a-MSH 1 reads 16-16 (level +5000)|Not counted|1|–|spike; level fitted|
|Fig5a a-MSH 1 read 30, a-MSH 2 read 23|Not counted|2|–|far from the trace level|
|Fig5a a-MSH 2 reads 12-12 (level +5000)|Not counted|1|–|spike; level fitted|
|Fig5a a-MSH 3 reads 47-47 (level +5000)|Not counted|1|–|spike; level fitted|
|Fig5a si-STIM1#1+a-MSH 1 reads 8-72 (level 6000)|Not counted|65|–|step; level fitted|
|Fig5a si-STIM1#1+a-MSH 2 reads 11-72 (level 5500)|Not counted|62|–|step; level fitted|
|Fig5a si-STIM1#1+a-MSH 2 reads 16-16 (level 10500)|Not counted|1|–|spike; level fitted|
|Fig5a si-STIM1#1+a-MSH 3 reads 16-35 (level 5500)|Not counted|20|–|step; level fitted|
|Fig5a si-STIM1#1+a-MSH 3 reads 36-69 (level 5000)|Not counted|34|–|step; level fitted|
|Fig5a si-STIM1#1+a-MSH 3 reads 70-72 (level 5500)|Not counted|3|–|step; level fitted|
|Fig5a si-STIM1#2+a-MSH 1 reads 19-44 (level 5000)|Not counted|26|–|step; level fitted|
|Fig6c Control 1 reads 45-45 (level 5500)|Not counted|1|–|spike; level fitted|
|Fig6c Control 2 reads 50-50 (level 5500)|Not counted|1|–|spike; level fitted|
|Fig6c a-MSH 1 reads 15-15 (level +5000)|Not counted|1|–|spike; level fitted|
|Fig6c a-MSH 1 reads 27-72 (level +500)|Not counted|46|–|step; level fitted|
|Fig6c a-MSH 1 read 39|Not counted|1|–|far from the trace level|
|Fig6c a-MSH 2 reads 1-1 (level -5000)|Not counted|1|–|spike; level fitted|
|Fig6c a-MSH 2 reads 28-28 (level +5000)|Not counted|1|–|spike; level fitted|
|Fig6c a-MSH 3 reads 21-21 (level +5000)|Not counted|1|–|spike; level fitted|
|Fig6c oligomycin 1 reads 44-44 (level 5500)|Not counted|1|–|spike; level fitted|
|Fig6c oligomycin 3 reads 33-33 (level 5500)|Not counted|1|–|spike; level fitted|
|Fig6c a-MSH+oligomycin 1 reads 24-68 (level 5800)|Not counted|45|–|step; level fitted|
|Fig6c a-MSH+oligomycin 2 reads 17-17 (level 5800)|Not counted|1|–|spike; level fitted|
|Fig6c a-MSH+oligomycin 2 reads 25-72 (level 5711)|Not counted|48|–|step; level fitted|
|Fig6c a-MSH+oligomycin 3 reads 7-72 (level 6200)|Not counted|66|–|step; level fitted|
|Fig6c a-MSH+oligomycin 3 reads 51-51 (level 4200)|Not counted|1|–|spike; level fitted|
|Fig5k a-MSH 1-3 reads 1-5|Not counted|15|–|level not found (follows the seed-2025 draws to within a few counts)|
|Fig5k a-MSH 1-3 reads 37-72|Not counted|108|–|level close to a line of 86-120 counts per read but no exact rule found|
|Fig5k a-MSH+BAPTA-AM 1-3 read 1|Not counted|3|–|level not found|
|Fig5k Control 1-3|Not counted|216|–|no stream found|
|Fig8c, all 9 traces|Not counted|648|–|no stream found|

Only the first two kinds (the screen's match and accepted extensions) are counted; there are no accepted extensions here.

## Blocks by seed

Four seeds in two NumPy generators. Positions count normal draws only: trace *k*, read *r* is normal 147*k* + *r* (Fig5a, Fig6c) or 145*k* + *r* (Fig5k).

| Seed | Generator | Blocks | Cells | Normal draws used (0-based) | Where |
|---|---|---|---|---|---|
| 42 | NumPy `default_rng` (PCG64) | 20 | 647 | 20 runs from 1 to 2571 | Fig5a columns A–L, rows 3–74 (counted rows per column in claims.csv) |
| 123 | NumPy `default_rng` (PCG64) | 21 | 650 | 21 runs from 1 to 1623 | Fig6c columns B–M, rows 3–74 (counted rows per column in claims.csv) |
| 2025 | NumPy `default_rng` (PCG64) | 3 | 93 | 3 runs from 6 to 326 | Fig5k columns E–G (α-MSH), rows 8–38 |
| 1 | NumPy legacy `RandomState` (`np.random.seed`) | 3 | 213 | 3 runs from 2 to 362 | Fig5k columns H–J (α-MSH+BAPTA-AM), rows 4–74 |
| **Total** | | **47** | **1603** | | |

Each sheet has its own seeds, all common choices. Seed 2025 is restarted in `Fig7d` (see Figure 7). Fig5a's six skipped traces (normals 441–1322) appear nowhere in the Source Data.

## Figure 7 and the draws that looked unused

In sheets `Fig7b` and `Fig7d`, each value is a green/red ratio. Both channels are built from 73-plus-72-draw series like the Fig5k traces, and `Fig7d` restarts the Fig5k seed 2025. `python fig7.py` reproduces 21 of 24 traces: 1,533 cells, with 22 fitted constants, all within 5×10⁻⁷. These cells are not scored below. Details are in [FIG7.md](FIG7.md).

## Supporting observations

From `python checks.py`:

1. **Whole counts.** For every trace, some first count between 1,000 and 40,000 turns all 73 values into whole numbers: 12 of 12 traces in Fig5a, 12 of 12 in Fig6c, 9 of 9 in Fig5k, 9 of 9 in Fig8c.
2. **Storage.** All 3,090 transcribed values have at most 10 characters.
3. **Bars.** Fig5b: 12 of 12 values equal Fig5a at 180 min; Fig6d: 12 of 12 equal Fig6c.
4. **Tukey tests.** All 12 mean differences and adjusted P values printed under Fig5b and Fig6d recompute from these values (for example Fig5b Control vs. α-MSH: 0.7362, P 0.0001).
5. **Shared first count.** Fig5k α-MSH 3 and Fig5k Control 3 both have first count 12,082.
6. **Authors' code and data.** No code is linked and there is no code availability statement. Only proteomics data are deposited ("JPST003803 and PXD063939"). No simulation is disclosed.
7. **Figures.** Every mark in Figs. 5a, 5b, 5k, 6c, 6d matches the file (±0.002).

## Not explained

- **Three single reads** far from their trace's level: Fig5a α-MSH 1 at 150 min, Fig5a α-MSH 2 at 115 min, Fig6c α-MSH 1 at 195 min.
- **428 step and spike cells** reproduce only with levels fitted to them (for example 5,711 counts).
- **Fig5k α-MSH at 5–25 and 185–360 min** follow the seed-2025 draws to within a few counts, but no exact level was found. Also not found: Fig5k α-MSH+BAPTA-AM at 5 min and the Fig5k divisors.
- **Fig5k Control and Fig8c**: no stream found by the screen or the follow-up search (`extension_search.md`).
- **Fig7d α-MSH+2DG, Fig7g, Fig7i, FigSup2a**: not matched (see FIG7.md).

Possible explanations, neutrally: placeholder traces never replaced by measurements, manual edits of single cells, or a route not considered here.

## Open checks

- Fig8c +α-MSH+MFI8 2 correlates with the seed-123 draws of Fig6c oligomycin 2 (r = 0.89), but no exact rule was found.
- A level rule for Fig5k α-MSH at 5–25 and 185–360 min.

## Technical notes

- `default_rng` is PCG64 with ziggurat normals; the unused `integers(0, 73)` call advances the stream between traces.
- `np.random.seed(1)` is the legacy Mersenne Twister with polar normals made in pairs; 145 normals per trace is odd, so a cached normal carries into the next trace. Calling the same functions in the same order keeps this right.
- `round(x, 8)` (positive) or `round(x, 7)` (negative) gives the 10-character value Excel stores.

## Status

- Found with `rngdetect` version 0.3.0 (PMC Open Access supplementary-spreadsheet screen, 2026-12-12).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match. It does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Chance of a coincidental match

This repository counts 1,603 independent published values in 47 groups, with 25 fitted constants. They carry 18,181.0 bits of evidence, of which 832.3 bits pay for the search that found them. Across the whole Europe PMC screen (about 1.3 billion number sequences), the chance that unrelated data would match a generator stream this well is less than 1 in a trillion. Not counted: 24 derived and 1,466 near-miss, repeated or untested values. The figure bounds coincidence only. It does not say why the values equal the generator's output.

Computed by `rngdetect` from `claims.csv` and `compare.csv`; the per-group numbers are in `chance.json`.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Source_data.xlsx [Fig5a] H13:H74 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.13270250393584201, 0.0788632121901533, 1991)` | — | 1929–1990 | 0 of 60 |
| F1B2 | Source_data.xlsx [Fig5a] H2:H12 | `rng = np.random.default_rng(42)`, then `rng.normal(0.025080311736346426, 0.07879910618416953, 1929)` | — | 1918–1928 | 1 of 9 |
| F1B3 | Source_data.xlsx [Fig5a] J34:J45 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.32341863496769, 0.06766936850332654, 2257)` | — | 2245–2256 | 0 of 10 |
| F1B4 | Source_data.xlsx [Fig5a] J54:J63 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.12038782373364978, 0.0676744061705918, 2275)` | — | 2265–2274 | 0 of 10 |
| F1B5 | Source_data.xlsx [Fig5a] J65:J74 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.12041985031755179, 0.06771553181089122, 2286)` | — | 2276–2285 | 0 of 9 |
| F1B6 | Source_data.xlsx [Fig5a] I49:I57 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.22042638189026934, 0.07803418779996049, 2121)` | — | 2112–2120 | 0 of 7 |
| F1B7 | Source_data.xlsx [Fig5a] B32:B39 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.06162551937722045, 0.05779813968916377, 186)` | — | 178–185 | 1 of 7 |
| F1B8 | Source_data.xlsx [Fig5a] I18:I25 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.1424100282427469, 0.07794651308516064, 2089)` | — | 2081–2088 | 0 of 8 |
| F1B9 | Source_data.xlsx [Fig5a] L58:L65 | `rng = np.random.default_rng(42)`, then `rng.normal(-0.0651070255104988, 0.07189836108126935, 2572)` | — | 2564–2571 | 0 of 6 |
| F2B1 | Source_data.xlsx [Fig5k] H4:H74 | `np.random.seed(1)`, then `np.random.normal(-0.8018429870104103, 0.009909157365061342, 73)` | — | 2–72 | 0 of 70 |
| F2B2 | Source_data.xlsx [Fig5k] I4:I74 | `np.random.seed(1)`, then `np.random.normal(-0.7872085714194957, 0.010640950872453448, 218)` | — | 147–217 | 0 of 71 |
| F2B3 | Source_data.xlsx [Fig5k] J4:J74 | `np.random.seed(1)`, then `np.random.normal(-0.7837237964863526, 0.010815302174141546, 363)` | — | 292–362 | 0 of 69 |
| F3B1 | Source_data.xlsx [Fig5k] E8:E38 | `rng = np.random.default_rng(2025)`, then `rng.normal(-0.5208090960995714, 0.02396647307576481, 37)` | — | 6–36 | 0 of 30 |
| F3B2 | Source_data.xlsx [Fig5k] F8:F38 | `rng = np.random.default_rng(2025)`, then `rng.normal(-0.4346496268026374, 0.028281109684119014, 182)` | — | 151–181 | 1 of 31 |
| F3B3 | Source_data.xlsx [Fig5k] G8:G38 | `rng = np.random.default_rng(2025)`, then `rng.normal(-0.5034326584476171, 0.02482988383281107, 327)` | — | 296–326 | 1 of 30 |
| F4B1 | Source_data.xlsx [Fig6c] J20:J30 | `rng = np.random.default_rng(123)`, then `rng.normal(0.043882805461396716, 0.06425145583027501, 1209)` | — | 1198–1208 | 1 of 10 |
| F4B2 | Source_data.xlsx [Fig6c] M26:M36 | `rng = np.random.default_rng(123)`, then `rng.normal(-0.03992305495949292, 0.06202465334602835, 1658)` | — | 1647–1657 | 0 of 9 |
| F4B3 | Source_data.xlsx [Fig6c] L29:L38 | `rng = np.random.default_rng(123)`, then `rng.normal(-0.17203111795908613, 0.058015669581050235, 1512)` | — | 1502–1511 | 0 of 10 |
| F4B4 | Source_data.xlsx [Fig6c] M13:M22 | `rng = np.random.default_rng(123)`, then `rng.normal(-0.039870408815999486, 0.06193590060605982, 1644)` | — | 1634–1643 | 0 of 10 |
| F4B5 | Source_data.xlsx [Fig6c] H29:H37 | `rng = np.random.default_rng(123)`, then `rng.normal(0.08547965736307271, 0.06685967850849718, 921)` | — | 912–920 | 0 of 7 |
| F4B6 | Source_data.xlsx [Fig6c] B59:B66 | `rng = np.random.default_rng(123)`, then `rng.normal(0.06480197344398506, 0.06558334467642661, 65)` | — | 57–64 | 0 of 6 |
| F4B7 | Source_data.xlsx [Fig6c] D58:D64 | `rng = np.random.default_rng(123)`, then `rng.normal(-0.05269271863488109, 0.05830313313633072, 358)` | — | 351–357 | 0 of 5 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| File | What it is |
|---|---|
| `README.md` | This write-up. |
| `recipe.md` | The recipe in brief. |
| `source_data_kinetic_traces.csv` | Transcription of sheets Fig5a, Fig5b, Fig5k, Fig6c, Fig6d, Fig8c, one row per cell. |
| `FIG7.md`, `fig7.py`, `source_data_fig7.csv`, `compare_fig7.csv` | Figure 7 write-up, generator, transcription, comparison. |
| `source_data_tukey.csv` | Transcription of the Tukey tables printed in Fig5b and Fig6d. |
| `replay.py` | Regenerates the traces, compares every cell, writes `compare.csv`. |
| `compare.csv` | Published, generated and difference for every cell. |
| `generate.py` | The Finding program in full; writes `generated_traces.csv`. |
| `checks.py` | Checks that need no generator. |
| `claims.csv` | Every group of cells, its tier and fitted constants. |
| `chance.json` | The scorer's counts and evidence. |
| `extension_search.md`, `.json` | Follow-up search of the unreproduced columns. |
| `make_overlays.py` | Figure comparison (article PDF in `sources/`). |
| `fetch_sources.py` | Downloads the PDF. |
| `figure_comparison.csv`, `figure_points.csv` | Counts; measured marks. |
| `overlays/` | Replots. |
| `requirements.txt` | NumPy, SciPy, PyMuPDF, matplotlib. |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python fig7.py
python make_overlays.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "This study was partially supported by the MEXT/JSPS KAKENHI [Grant Nos. 22K15399, 22H05574, 24H01327, and 24K18382 (for IS), 23K14185 and 22K20637 (for NI), 21K06844 (for RI), 23K02691, 20H04911 and 20H03454 (for SY)], the Uehara Memorial Foundation (for IS and SY), the Kowa Life Science Foundation (to IS)], the Takeda Science Foundation (2025) (for SY), the Daiichi Sankyo Foundation of Life Science (for SY) and AMED [Grant No. JP20gm5010002 and JP25gm2110001 (to SY)]."
