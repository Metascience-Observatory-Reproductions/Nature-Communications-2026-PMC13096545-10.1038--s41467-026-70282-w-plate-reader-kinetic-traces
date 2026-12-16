# Recipe

**Plain recipe:** Each plate-reader trace in Source Data sheets Fig5a and Fig6c is 73 whole-number counts. A count is a level plus normal noise from NumPy's `default_rng(42)` (Fig5a) or `default_rng(123)` (Fig6c), rounded down. The level is 6,500, or for α-MSH one shared line from 7,000 down to 1,400 at 180 min. Each trace is stored divided by its first count, minus 1, drawn in column order. Fig5k uses `default_rng(2025)` for α-MSH (level 6,000) and `np.random.seed(1)` for BAPTA-AM (level 3,000).

**Generator and seed:** NumPy PCG64 42, 123 and 2025; legacy RandomState 1.

**Stream positions:** 73 normals per trace. After each trace come 74 unused normals and one `integers(0, 73)` (Fig5a/6c), or 72 unused normals (Fig5k). Fig5a skips 6 traces before α-MSH.

**Independent values counted:** 1,603. The scorer gives 25 fitted constants and 17,348.7 bits of excess, a chance of less than 1 in a trillion.

**Fitted constants:** 6500; SDs 400/300/500/150; the line 7000/1400/2500/2300; the unused-draw counts; Fig5k levels 6000/3000 and six divisors.

**Derived values:** the 24 bars of Fig5b and Fig6d copy the 180 min read.

**Not reproduced:**
- 428 cells need a step or one-read level fitted to them (e.g. 5,711). They match but are not counted.
- 3 single cells are not reproduced.
- In Fig5k: α-MSH at 5–25 and 185–360 min, BAPTA-AM at 5 min, the divisors, and Control.
- Fig8c.

**Authors' code and data:** none linked. Only proteomics data are deposited. No simulation is disclosed.

**Verdict:** finding (agree).
