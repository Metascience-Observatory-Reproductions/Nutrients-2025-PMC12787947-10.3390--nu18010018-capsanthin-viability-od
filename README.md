# Reproducing data in "Exploring the Neuroprotective Properties of Capsanthin: Antioxidant Defense and Inflammatory Responses" with a random number generator

**Summary**

- 708 of the 2,070 OD values in Supplementary Table S1 (sheet `Viability OD`) equal output of NumPy's legacy random-number generator with seed 42 (`np.random.RandomState(42).standard_normal()`): 468 to the last bit, the rest within 4.4e-16.
- Two recipes. (1) In the 24 rows of 6 h glutamate treatments and their controls, columns G-R are `a + b * draw`, 12 draws per row; the treatment rows use draws 0-143 in turn and the control rows use the same draws 0-143 again. (2) In the 28 capsanthin, DMSO-control and absolute-control rows (6, 24, 48 and 72 h), all 15 values are 15 draws standardised and scaled to the row's mean and SD, then placed in the row in a reordered sequence; every 24, 48 and 72 h row uses draws 0-14.
- The paper presents the sheet as raw measurements: "Raw OD values for all viability experiments are provided in Supplementary Table S1 (Excel file)" (Section 2.3). No simulation is mentioned.
- In 135 of the sheet's 138 rows the 15 values have a mean and SD that are round numbers (for example 0.519 and 0.010), including the 86 rows no generator search reproduced.
- Supplementary Figures S1 and S2 plot the rows' means and SDs; all 52 bar heights agree with the file within ±0.003 OD, and 43 of 52 error bars do.

## Paper

Ramóna Pap, Edina Pandur, Gergely Jánosa, Adrienn Horváth, Kitti Tamási, Katalin Sipos, Attila Agócs, József Deli. "Exploring the Neuroprotective Properties of Capsanthin: Antioxidant Defense and Inflammatory Responses". *Nutrients* 18(1), 18 (2025/2026). DOI: [10.3390/nu18010018](https://doi.org/10.3390/nu18010018). Europe PMC: [PMC12787947](https://europepmc.org/article/PMC/PMC12787947).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the supplementary material from the article page, <https://www.mdpi.com/article/10.3390/nu18010018/s1> (the zip `nutrients-18-00018-s001.zip`), and open `Supplementary Table S1.xlsx`, sheet `Viability OD`. The 15 replicate OD values of each treatment are in columns D-R. The reproduced cells are G4:R27 (6 h glutamate rows 4-15 and their controls, rows 16-27) and D100:R127 (capsanthin, DMSO-control and absolute-control rows). `viability_od.csv` in this repository is a transcription of the whole sheet (rows 4-141, with each value at full stored precision), so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Nutrients-2025-PMC12787947-10.3390--nu18010018-capsanthin-viability-od.git
   cd Nutrients-2025-PMC12787947-10.3390--nu18010018-capsanthin-viability-od
   ```
3. **Install.** You need Python 3. The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy versions.
   ```
   pip install -r requirements.txt
   ```
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   6 h glutamate and control rows 4-27, columns G-R (a + b*z): 288 cells
   capsanthin / DMSO / control rows 100-127, columns D-R (standardised draws): 420 cells
   identical to the last bit: 468; largest |published - generated|: 4.4e-16
   708 of 708 cells reproduced by NumPy RandomState(42) (|diff| <= 1e-15).
   ```
   Success is the last line `708 of 708 ...` and exit status 0. The script writes `compare.csv` with the published value, the generated value and their difference for every reproduced cell.
5. **Check it by hand, without this repository's code.** Paste into a Python session:
   ```python
   import numpy as np
   z = np.random.RandomState(42).standard_normal(15)
   v = (z - z.mean()) / z.std(ddof=1) * 0.03671512 + 0.54
   for x in v[:5]:
       print(repr(float(x)))
   ```
   It prints `0.5579619463819673`, `0.5345115866624023`, `0.5635375743666151`, `0.5958647638271384`, `0.5309703117527378`. These equal the published cells D100, E100, F100, G100 and H100 (6 h, "C-Absolute control"): 0.5579619463819673, 0.5345115866624023, 0.5635375743666151, 0.5958647638271384, 0.5309703117527378.

## Dataset

Supplementary Table S1 has one sheet, `Viability OD`, titled "Supplementary Table S1. Raw OD values and group-wise mean ± SD data from all viability experiments" with the note "Raw OD values for the viability of different treatments and controls, measured colorimetrically at 600 nm using a Multiskan GO spectrophotometer. (n=15, 3 independent experiments in quintuplicate)". It has 138 treatment rows (6 to 72 h; glutamate 1-20 mM and their controls, capsanthin 5-10 ng/µL and DMSO controls, and the combined treatments), each with 15 values in columns D-R and Excel formulas for the mean and SD.

What the paper says about it:
- Section 2.3 (Viability Measurements): "Raw OD values for all viability experiments are provided in Supplementary Table S1 (Excel file)".
- Supplementary Materials: "Table S1. Raw OD values from cell viability assays (In Vitro Toxicology colorimetric assay, 600 nm). Data are provided as an Excel file."
- Data Availability Statement: "Data is contained within the article and Supplementary Material."
- Section 2.15 (Statistics): "Within each experiment, reaction measurements were performed in technical triplicate", and the number of independent experiments for cell viability is n = 5.

The reproduced rows are plotted in Supplementary Figures S1 (capsanthin and DMSO, 6-72 h) and S2A-B (6 h glutamate and controls). The words "simulated", "random", "synthetic" and "seed" do not occur in the article.

## Finding

The complete program that generates all 708 reproduced values (it is also `generate.py`, which writes them to `generated_values.csv`):

```python
import csv
import numpy as np

COLUMNS = ["D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P", "Q", "R"]

# One stream: NumPy's legacy generator with seed 42. Draws 0-143 are all that is needed.
z = np.random.RandomState(42).standard_normal(144)

# Part 1. 6 h glutamate rows (sheet rows 4-15) and their controls (rows 16-27), columns G-R.
# Each row takes 12 draws and maps them as a + b * draw.
# sheet row: (first draw, a, b)
SIX_H = {
    4: (0, 0.5135026060294445, 0.014732084621923828),
    5: (12, 0.5416255901463742, 0.021905530932893876),
    6: (24, 0.5294112997358056, 0.02442296767660304),
    7: (36, 0.5227656871436361, 0.02415095101111847),
    8: (48, 0.5102629155368157, 0.012804942072003564),
    9: (60, 0.5161159244178476, 0.011975766653317075),
    10: (72, 0.5198134165919911, 0.008941177520383436),
    11: (84, 0.5182329077682527, 0.014926524077402845),
    12: (96, 0.5155382638842747, 0.0276526098446986),
    13: (108, 0.49459145022743883, 0.010112931942687966),
    14: (120, 0.4691842225634745, 0.01922695806956463),
    15: (132, 0.4594121068697602, 0.02137458934377052),
    16: (0, 0.5059640747577178, 0.016216224103125718),
    17: (12, 0.5228878069598683, 0.012066907818196911),
    18: (24, 0.5142382015396425, 0.012230063289138438),
    19: (36, 0.5197510034660213, 0.015700024980976345),
    20: (48, 0.5207704404370074, 0.008954369349719174),
    21: (60, 0.5088420757273158, 0.01318304910031834),
    22: (72, 0.5099010984991394, 0.005370491618364164),
    23: (84, 0.5215937229549459, 0.01939835536394707),
    24: (96, 0.5163422027579526, 0.012443976922763828),
    25: (108, 0.5162859108063514, 0.007063842740554151),
    26: (120, 0.5174377114873526, 0.010523358323015285),
    27: (132, 0.5180990385942762, 0.013811610804642369),
}

# Part 2. Capsanthin, DMSO and absolute-control rows (sheet rows 100-127), columns D-R.
# Each row takes 15 draws, scales them to the row's mean and SD, and places them in the
# columns in the listed order (the k-th entry says which of the 15 draws goes in column k).
# sheet row: (first draw, mean, SD, order)
STANDARDISED = {
    100: (0, 0.54, 0.03671512, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]),
    101: (15, 0.53, 0.02007486, [0, 1, 2, 3, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14]),
    102: (30, 0.523, 0.016643317, [0, 1, 2, 4, 3, 5, 6, 8, 7, 10, 9, 11, 12, 14, 13]),
    103: (45, 0.53, 0.050209561, [0, 1, 2, 3, 4, 6, 5, 7, 10, 11, 9, 13, 12, 8, 14]),
    104: (60, 0.533666667, 0.021571586, [0, 1, 4, 3, 2, 7, 6, 5, 8, 9, 14, 13, 12, 11, 10]),
    105: (75, 0.538, 0.025159491, [0, 1, 4, 3, 2, 7, 10, 5, 6, 8, 9, 13, 11, 14, 12]),
    106: (90, 0.534333333, 0.019756855, [0, 1, 2, 4, 5, 3, 6, 14, 10, 7, 11, 9, 8, 12, 13]),
    107: (0, 0.573, 0.036373067, [0, 1, 7, 5, 6, 4, 3, 2, 9, 11, 8, 12, 10, 14, 13]),
    108: (0, 0.563, 0.009, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 13]),
    109: (0, 0.588, 0.028930952, [0, 1, 5, 2, 3, 6, 8, 4, 7, 10, 13, 9, 14, 12, 11]),
    110: (0, 0.581, 0.026153394, [0, 1, 2, 8, 14, 7, 4, 13, 10, 6, 9, 12, 11, 5, 3]),
    111: (0, 0.574666667, 0.003785939, [0, 1, 3, 13, 2, 6, 4, 10, 14, 12, 9, 8, 5, 11, 7]),
    112: (0, 0.578333333, 0.016802778, [0, 3, 4, 2, 1, 10, 6, 14, 5, 12, 13, 8, 7, 11, 9]),
    113: (0, 0.571666667, 0.002516611, [0, 13, 11, 7, 10, 3, 5, 2, 12, 8, 14, 9, 4, 6, 1]),
    114: (0, 0.552, 0.04014972, [0, 1, 11, 4, 8, 3, 2, 5, 6, 10, 14, 12, 13, 9, 7]),
    115: (0, 0.540666667, 0.040673497, [0, 11, 1, 9, 14, 4, 8, 6, 13, 2, 10, 5, 7, 3, 12]),
    116: (0, 0.567, 0.017578396, [0, 1, 10, 4, 12, 7, 11, 5, 14, 8, 13, 2, 9, 6, 3]),
    117: (0, 0.569666667, 0.011718931, [0, 2, 3, 4, 6, 7, 11, 14, 9, 8, 12, 5, 13, 10, 1]),
    118: (0, 0.565333333, 0.005033223, [1, 13, 0, 4, 12, 8, 3, 2, 7, 9, 10, 5, 6, 11, 14]),
    119: (0, 0.559333333, 0.044814432, [1, 2, 3, 4, 13, 8, 7, 9, 10, 14, 12, 11, 6, 5, 0]),
    120: (0, 0.568, 0.049426713, [1, 0, 3, 2, 7, 6, 9, 4, 13, 11, 5, 14, 10, 12, 8]),
    121: (0, 0.498, 0.03407345, [0, 5, 6, 9, 11, 8, 13, 7, 12, 10, 3, 4, 14, 2, 1]),
    122: (0, 0.502333333, 0.01040833, [0, 8, 9, 6, 5, 2, 4, 3, 11, 14, 12, 7, 13, 10, 1]),
    123: (0, 0.507, 0.005291503, [0, 14, 7, 5, 3, 4, 2, 10, 1, 13, 12, 9, 8, 6, 11]),
    124: (0, 0.507666667, 0.030038864, [0, 4, 1, 12, 9, 13, 11, 6, 10, 7, 5, 2, 3, 8, 14]),
    125: (0, 0.506333333, 0.0260832, [0, 2, 11, 6, 5, 8, 3, 10, 4, 7, 9, 13, 12, 14, 1]),
    126: (0, 0.51, 0.045133136, [0, 2, 10, 4, 6, 9, 8, 7, 5, 3, 11, 12, 13, 14, 1]),
    127: (0, 0.49, 0.034, [0, 2, 10, 7, 5, 6, 3, 4, 8, 9, 11, 12, 13, 14, 1]),
}

cells = []   # (cell, value)

# Part 1: 12 draws per row, a + b * draw, in columns G to R
for row, (first, a, b) in SIX_H.items():
    for i in range(12):
        cells.append((COLUMNS[3 + i] + str(row), a + b * z[first + i]))

# Part 2: 15 draws per row, standardised (sample SD), scaled to the row's mean and SD
for row, (first, mean, sd, order) in STANDARDISED.items():
    x = z[first:first + 15]
    values = (x - x.mean()) / x.std(ddof=1) * sd + mean
    for i in range(15):
        cells.append((COLUMNS[i] + str(row), values[order[i]]))

with open("generated_values.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["cell", "value"])
    for cell, value in cells:
        writer.writerow([cell, repr(float(value))])
```

- **Distribution.** Standard normal draws, mapped linearly. In Part 2 the mean and SD are the row's own mean and sample SD; they are round numbers (0.54, 0.563, 0.009) or numbers given to 9 decimals (0.533666667, 0.03671512). In Part 1, `a` and `b` are two constants per row fitted to the published row; the row's mean and SD over all 15 columns D-R are again round (row 4: 0.519 and 0.010), which is what you get if 15 numbers (the 12 draws and the three values in D-F) are scaled together to a target mean and SD.
- **Stream positions.** One stream, seed 42. Part 1: the twelve 6 h glutamate rows take draws 0-143, 12 per row in sheet order; the twelve 6 h control rows take the same draws 0-143 again, so each treatment row is a linear image of its own control row in columns G-R. Part 2: the seven 6 h rows (100-106) take draws 0-104, 15 per row; each of the 21 rows at 24, 48 and 72 h (107-127) takes draws 0-14 again.
- **Order.** Rows 100 and 108 hold their draws in drawn order apart from one swapped pair in row 108; the other rows hold them reordered, increasingly so in the later rows. The orderings are listed in the program; how they arose is not explained (see "Not explained").
- **Derived columns.** The `mean` and `SD` columns are Excel formulas (`AVERAGE`, `STDEVA`) over D-R.
- The paper does not say that any values were simulated or generated.

To run it and check it against the published values, see "How to reproduce".

## Published vs generated values

The first and last cells of each block, and the reordered cells mentioned above, from `compare.csv` (all 708 cells are there):

| Cell | Treatment | Recipe | Draw | Published | Generated | Diff |
|---|---|---|---|---|---|---|
| G4 | G1-1mM glutamate | a + b*z | 0 | 0.520820240964513 | 0.5208202409645132 | -2.22e-16 |
| R4 | G1-1mM glutamate | a + b*z | 11 | 0.5066414358888995 | 0.5066414358888998 | -2.22e-16 |
| G5 | G2-2mM glutamate | a + b*z | 12 | 0.5469259021707574 | 0.5469259021707573 | 1.11e-16 |
| R15 | G20-20mM glutamate | a + b*z | 143 | 0.463358579774844 | 0.463358579774844 | 0 |
| G16 | C1-control of 1mM glutamate | a + b*z | 0 | 0.514018902778142 | 0.5140189027781422 | -2.22e-16 |
| R27 | C20-control of 20mM glutamate | a + b*z | 143 | 0.5206491295896838 | 0.5206491295896838 | 0 |
| D100 | C-Absolute control | standardised | 0 | 0.5579619463819673 | 0.5579619463819673 | 0 |
| R100 | C-Absolute control | standardised | 14 | 0.4759149589891187 | 0.4759149589891187 | 0 |
| H101 | D5-DMSO control of 5ng/µL capsanthin | standardised | 20 | 0.5778019984674662 | 0.5778019984674662 | 0 |
| I101 | D5-DMSO control of 5ng/µL capsanthin | standardised | 19 | 0.5035307995776576 | 0.5035307995776576 | 0 |
| D106 | CAP10-10ng/µL capsanthin | standardised | 90 | 0.5470281343512263 | 0.5470281343512263 | 0 |
| R106 | CAP10-10ng/µL capsanthin | standardised | 103 | 0.5189088343887416 | 0.5189088343887416 | 0 |
| D107 | C-Absolute control | standardised | 0 | 0.590794605579437 | 0.590794605579437 | 0 |
| R107 | C-Absolute control | standardised | 13 | 0.5026204065272778 | 0.5026204065272778 | 0 |
| P108 | D5-DMSO control of 5ng/µL capsanthin | standardised | 12 | 0.5650967778019582 | 0.5650967778019582 | 0 |
| Q108 | D5-DMSO control of 5ng/µL capsanthin | standardised | 14 | 0.5472907943893978 | 0.5472907943893978 | 0 |
| R108 | D5-DMSO control of 5ng/µL capsanthin | standardised | 13 | 0.5455855669181128 | 0.5455855669181128 | 0 |
| D127 | CAP10-10ng/µL capsanthin | standardised | 0 | 0.5066336424063679 | 0.5066336424063679 | 0 |
| R127 | CAP10-10ng/µL capsanthin | standardised | 1 | 0.4849174603411803 | 0.48491746034118033 | -5.55e-17 |

## Supplementary Figures S1 and S2 compared with Supplementary Table S1

The bar charts show mean ± SD in OD. `make_overlays.py` reads each bar's height and error bar off the published raster images (calibrated from the figure's own axis line and its "0" and "0.7" labels; accuracy about ±1.5 pixels, ±0.003 OD) and compares them with the mean and SD of the file's 15 values for that row (`figure_comparison.csv`).

| Panel | Rows in the file | Reproduced cells | Bar heights within ±0.003 OD | Error bars within ±0.003 OD |
|---|---|---|---|---|
| S1A (6 h capsanthin) | 100-106 | 105 of 105 | 7 of 7 | 7 of 7 |
| S1B (24 h) | 107-113 | 105 of 105 | 7 of 7 | 7 of 7 |
| S1C (48 h) | 114-120 | 105 of 105 | 7 of 7 | 7 of 7 |
| S1D (72 h) | 121-127 | 105 of 105 | 7 of 7 | 7 of 7 |
| S2A (6 h glutamate) | 4-15 | 144 of 180 | 12 of 12 | 3 of 12 |
| S2B (6 h glutamate controls) | 16-27 | 144 of 180 | 12 of 12 | 12 of 12 |

- **S1A-D** plot the file's rows: every bar and error bar agrees with the row's mean and SD.
- **S2B** plots the file's rows in the same way.
- **S2A**: the bar heights agree with the file's means, but 9 of the 12 error bars differ from the file's SDs by more than 0.003 OD. In the file every G row has SD 0.010 or 0.020; the figure's error bars range from about 0.006 to 0.022 (for example G1: figure 0.006, file 0.010; G5: figure 0.019, file 0.010; G10: figure 0.020, file 0.010; G2: figure 0.013, file 0.020). G3, G4 and G20 agree.

## Figure overlays

Left: the published figure. Right: the same image with, for each bar, the file's mean ± SD for that row (orange diamond and caps) and each of the row's 15 OD values as a short dash right of the bar (red: reproduced by the generator; blue: not reproduced).

![Fig. S1A-B: published, and with the Supplementary Table S1 values drawn on top](overlays/figure_S1ab_overlay.png)

Fig. S1A-B of Pap et al. 2025 (CC BY 4.0), with the Supplementary Table S1 values drawn on top.

![Fig. S1C-D: published, and with the Supplementary Table S1 values drawn on top](overlays/figure_S1cd_overlay.png)

Fig. S1C-D of Pap et al. 2025 (CC BY 4.0), with the Supplementary Table S1 values drawn on top.

![Fig. S2A-B: published, and with the Supplementary Table S1 values drawn on top](overlays/figure_S2ab_overlay.png)

Fig. S2A-B of Pap et al. 2025 (CC BY 4.0), with the Supplementary Table S1 values drawn on top.

## Supporting observations

`python checks.py` (no generator needed) prints nine numbered observations. In short:

1. In 135 of 138 rows the mean and sample SD of the 15 values are round to within 1e-12 (86 rows at 3 decimals or fewer, e.g. row 4: mean 0.519, SD 0.010). The exceptions are rows 76, 83 and 128.
2. Rows 76 and 83 (72 h G1 and G8) hold values with 8 decimals (e.g. 0.52292449); every other row holds 15-17 significant digits.
3. In columns G-R, each 6 h glutamate row and its own control row correlate with r = 1 (1 - r ≤ 3.3e-16) for all 12 pairs; in columns D-F the same pairs correlate between -0.99 and 0.84.
4. In the 6 h rows, the three values in D-F lie within 0.0010 OD of each other (median range 0.0003) and 0.38-0.49 SD above the row mean, while G-R span 0.0225-0.0913 OD.
5. Rows 100 and 107-127 (22 rows) hold the same 15 numbers up to a linear map and order (correlation of sorted values 1 to 15 decimals); no other row comes closer than 0.981.
6. In rows 128-134 (24 h combined treatments) the SD formula points at the 48 h rows 135-141 (row 128: `=STDEVA(D135:R135)`).
7. The sheet says "n=15, 3 independent experiments in quintuplicate"; Section 2.15 gives n = 5 for viability with technical triplicates; the Figure S1-S3 captions say n=5.
8. Figure S2A marks G10, G15 and G20 as different from the controls. A one-way ANOVA with LSD comparisons on the file's 6 h rows (n = 15 each) gives p < 0.05 for G10, G15 and G20, and also for G2, G3 (p = 4.5e-03 each), G5 and G7 (p = 4.2e-02 each).
9. Bars and error bars of Figures S1 and S2, as in the table above.

## Not explained

- **The other 86 rows** (24, 48 and 72 h glutamate treatments and controls, rows 28-99, and the combined treatments, rows 128-141; 1,290 values) are not reproduced. `screen/search_seeds.py` compared each row's sorted values with every 15-draw window at positions 0-2999 of five NumPy streams (legacy `RandomState` normal and uniform, `default_rng` normal and uniform, `Generator(MT19937)` normal) for seeds 0-2000 and 18 other common seeds, which would find any linear map and any reordering; it found nothing (`screen/search_seeds_result.txt`). `rngdetect screen` (main index, all its generators and seeds; ordered, sorted and trend passes, on CPU) found no match in these 86 rows (101 sequences tested, 0 hits; `screen/unmatched_rows_screen.json`). 83 of these 86 rows still have a round mean and SD (observation 1).
- **Columns D-F of the 6 h rows 4-27** (72 values) are not reproduced; no window of three seed-42 draws (normal or uniform, positions 0-49,999) gives them. They are close together and above the row mean (observation 4).
- **The orderings** of the draws in rows 101-127. They are not `RandomState(s).permutation(15)` for any seed s from 0 to 199,999 (checked while preparing this repository, not part of the scripts).
- **The constants** `a` and `b` of Part 1 are fitted to the published rows; they correspond to scaling 15 numbers (D-F plus the 12 draws) to the row's mean and SD, but without D-F's pre-scaling values they cannot be derived independently.
- **Figure S2A error bars** differ from the file's SDs in 9 of 12 bars.
- **Figure 1** (24 h and 48 h combined treatments) corresponds to rows 128-141, which are not reproduced; it was not compared.
- 28 of the 420 standardised cells differ from the published value by 1 unit in the last place; this depends on the order of floating-point operations, which the authors' program may have done differently.

## Open checks

- An earlier version of this work (a dissertation or preprint by the first or senior author) was not searched for, because web access was not available while preparing this repository.
- The screen of the 86 unreproduced rows used the main index without the `--deep` pass; the VBA, Analysis ToolPak and SPSS indexes were not tried.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-12).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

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

## Technical notes

- `np.random.RandomState(42).standard_normal(n)` uses the polar method and caches the second value of each pair, so drawing 15 values at a time (as for rows 100-106) gives the same sequence as drawing 144 at once and slicing.
- Part 2 standardises with NumPy's `x.mean()` and `x.std(ddof=1)` and computes `(x - mean) / sd * SD + MEAN`; other operation orders change up to a few cells by 1 unit in the last place.
- The values are compared at full double precision; `replay.py` accepts |difference| ≤ 1e-15.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5396178191, 0.0369309534, 15)` | — | 0–14 | 15 of 15 |
| F1B2 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5629063158, 0.0090529074, 13)` | — | 0–12 | 13 of 13 |
| F1B3 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.513502606, 0.0147320846, 12)` | — | 0–11 | 12 of 12 |
| F1B4 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5416255901, 0.0219055309, 24)` | — | 12–23 | 12 of 12 |
| F1B5 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5294112997, 0.0244229677, 36)` | — | 24–35 | 12 of 12 |
| F1B6 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5227656871, 0.024150951, 48)` | — | 36–47 | 12 of 12 |
| F1B7 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5102629155, 0.0128049421, 60)` | — | 48–59 | 12 of 12 |
| F1B8 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5161159244, 0.0119757667, 72)` | — | 60–71 | 12 of 12 |
| F1B9 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5198134166, 0.0089411775, 84)` | — | 72–83 | 12 of 12 |
| F1B10 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5182329078, 0.0149265241, 96)` | — | 84–95 | 12 of 12 |
| F1B11 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5155382639, 0.0276526098, 108)` | — | 96–107 | 12 of 12 |
| F1B12 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.49459145023, 0.01011293194, 120)` | — | 108–119 | 12 of 12 |
| F1B13 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.46918422256, 0.01922695807, 132)` | — | 120–131 | 12 of 12 |
| F1B14 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.45941210687, 0.02137458934, 144)` | — | 132–143 | 12 of 12 |
| F1B15 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.522887807, 0.0120669078, 24)` | — | 12–23 | 12 of 12 |
| F1B16 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5142382015, 0.0122300633, 36)` | — | 24–35 | 12 of 12 |
| F1B17 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5197510035, 0.015700025, 48)` | — | 36–47 | 12 of 12 |
| F1B18 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5207704404, 0.0089543693, 60)` | — | 48–59 | 12 of 12 |
| F1B19 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5088420757, 0.0131830491, 72)` | — | 60–71 | 12 of 12 |
| F1B20 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5099010985, 0.0053704916, 84)` | — | 72–83 | 12 of 12 |
| F1B21 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.521593723, 0.0193983554, 96)` | — | 84–95 | 12 of 12 |
| F1B22 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5163422028, 0.0124439769, 108)` | — | 96–107 | 12 of 12 |
| F1B23 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.51628591081, 0.00706384274, 120)` | — | 108–119 | 12 of 12 |
| F1B24 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5174377115, 0.0105233583, 132)` | — | 120–131 | 12 of 12 |
| F1B25 | Supplementary Table S1.xlsx | `np.random.seed(42)`, then `np.random.normal(0.5180990386, 0.0138116108, 144)` | — | 132–143 | 12 of 12 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| File | Contents |
|---|---|
| `viability_od.csv` | Transcription of sheet `Viability OD` (rows 4-141): incubation time, treatment, columns D-R, the cached mean and SD, the SD formula |
| `replay.py` | Regenerates the 708 cells with NumPy and writes `compare.csv`; exits non-zero on any mismatch |
| `generate.py` | The program shown under "Finding"; writes `generated_values.csv` |
| `compare.csv` | Published, generated and difference for every reproduced cell |
| `checks.py` | Observations that need no generator |
| `make_overlays.py` | Reads Figures S1 and S2 from the supplementary PDF, writes `overlays/` and `figure_comparison.csv` |
| `figure_comparison.csv` | Per bar: file mean and SD, figure mean and SD, differences |
| `overlays/` | The three comparison images |
| `screen/` | `search_seeds.py` and its result; `rngdetect` screen input and output for the unreproduced rows |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # needs sources/nutrients-4017437-supplementary.pdf from the supplementary zip
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This research was funded by Hungarian Scientific Research Fund (NKFI), funding number K 128253 for JD."
