"""Regenerate the reproduced OD values of Supplementary Table S1 (sheet "Viability OD") with
NumPy's legacy RandomState(42) and compare every one with the published cell.

Two recipes, both on np.random.RandomState(42).standard_normal():

1. 6 h glutamate rows (sheet rows 4-15) and 6 h control rows (16-27), columns G-R:
   value = a + b * z, with 12 draws per row. Rows 4-15 use draws 0-143 in order (12 per row);
   rows 16-27 restart the stream and use the same draws 0-143. a and b are two constants per
   row, fitted from the published row (listed below with full precision).
2. Capsanthin / DMSO / absolute-control rows (sheet rows 100-127), columns D-R:
   15 draws per row are standardised to mean 0 and sample SD 1, then scaled to the row's own
   mean and SD (round numbers such as 0.54 and 0.03671512) and placed in the row in the order
   given by ORDER. The 6 h rows 100-106 take draws 0-104 in turn (15 per row); every 24 h,
   48 h and 72 h row takes draws 0-14 again.

Writes compare.csv. Exits non-zero unless every cell listed here is reproduced
(|published - generated| <= TOL).
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-15            # the file stores 16-17 significant digits; 1 unit in the last place is ~1.1e-16
COLS = [chr(c) for c in range(ord("D"), ord("R") + 1)]   # the 15 replicate columns D-R

# Recipe 1: sheet row -> (first draw, a, b); value = a + b * z for 12 draws, columns G-R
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

# Recipe 2: sheet row -> (first draw, row mean, row SD); 15 draws, columns D-R
STANDARDISED = {
    100: (0, 0.54, 0.03671512), 101: (15, 0.53, 0.02007486), 102: (30, 0.523, 0.016643317),
    103: (45, 0.53, 0.050209561), 104: (60, 0.533666667, 0.021571586),
    105: (75, 0.538, 0.025159491), 106: (90, 0.534333333, 0.019756855),
    107: (0, 0.573, 0.036373067), 108: (0, 0.563, 0.009), 109: (0, 0.588, 0.028930952),
    110: (0, 0.581, 0.026153394), 111: (0, 0.574666667, 0.003785939),
    112: (0, 0.578333333, 0.016802778), 113: (0, 0.571666667, 0.002516611),
    114: (0, 0.552, 0.04014972), 115: (0, 0.540666667, 0.040673497), 116: (0, 0.567, 0.017578396),
    117: (0, 0.569666667, 0.011718931), 118: (0, 0.565333333, 0.005033223),
    119: (0, 0.559333333, 0.044814432), 120: (0, 0.568, 0.049426713),
    121: (0, 0.498, 0.03407345), 122: (0, 0.502333333, 0.01040833), 123: (0, 0.507, 0.005291503),
    124: (0, 0.507666667, 0.030038864), 125: (0, 0.506333333, 0.0260832),
    126: (0, 0.51, 0.045133136), 127: (0, 0.49, 0.034),
}
# ORDER[row][i] = which of the row's 15 draws (0-14) appears in column D+i
ORDER = {
    100: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14],
    101: [0, 1, 2, 3, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14],
    102: [0, 1, 2, 4, 3, 5, 6, 8, 7, 10, 9, 11, 12, 14, 13],
    103: [0, 1, 2, 3, 4, 6, 5, 7, 10, 11, 9, 13, 12, 8, 14],
    104: [0, 1, 4, 3, 2, 7, 6, 5, 8, 9, 14, 13, 12, 11, 10],
    105: [0, 1, 4, 3, 2, 7, 10, 5, 6, 8, 9, 13, 11, 14, 12],
    106: [0, 1, 2, 4, 5, 3, 6, 14, 10, 7, 11, 9, 8, 12, 13],
    107: [0, 1, 7, 5, 6, 4, 3, 2, 9, 11, 8, 12, 10, 14, 13],
    108: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 13],
    109: [0, 1, 5, 2, 3, 6, 8, 4, 7, 10, 13, 9, 14, 12, 11],
    110: [0, 1, 2, 8, 14, 7, 4, 13, 10, 6, 9, 12, 11, 5, 3],
    111: [0, 1, 3, 13, 2, 6, 4, 10, 14, 12, 9, 8, 5, 11, 7],
    112: [0, 3, 4, 2, 1, 10, 6, 14, 5, 12, 13, 8, 7, 11, 9],
    113: [0, 13, 11, 7, 10, 3, 5, 2, 12, 8, 14, 9, 4, 6, 1],
    114: [0, 1, 11, 4, 8, 3, 2, 5, 6, 10, 14, 12, 13, 9, 7],
    115: [0, 11, 1, 9, 14, 4, 8, 6, 13, 2, 10, 5, 7, 3, 12],
    116: [0, 1, 10, 4, 12, 7, 11, 5, 14, 8, 13, 2, 9, 6, 3],
    117: [0, 2, 3, 4, 6, 7, 11, 14, 9, 8, 12, 5, 13, 10, 1],
    118: [1, 13, 0, 4, 12, 8, 3, 2, 7, 9, 10, 5, 6, 11, 14],
    119: [1, 2, 3, 4, 13, 8, 7, 9, 10, 14, 12, 11, 6, 5, 0],
    120: [1, 0, 3, 2, 7, 6, 9, 4, 13, 11, 5, 14, 10, 12, 8],
    121: [0, 5, 6, 9, 11, 8, 13, 7, 12, 10, 3, 4, 14, 2, 1],
    122: [0, 8, 9, 6, 5, 2, 4, 3, 11, 14, 12, 7, 13, 10, 1],
    123: [0, 14, 7, 5, 3, 4, 2, 10, 1, 13, 12, 9, 8, 6, 11],
    124: [0, 4, 1, 12, 9, 13, 11, 6, 10, 7, 5, 2, 3, 8, 14],
    125: [0, 2, 11, 6, 5, 8, 3, 10, 4, 7, 9, 13, 12, 14, 1],
    126: [0, 2, 10, 4, 6, 9, 8, 7, 5, 3, 11, 12, 13, 14, 1],
    127: [0, 2, 10, 7, 5, 6, 3, 4, 8, 9, 11, 12, 13, 14, 1],
}


def main():
    z = np.random.RandomState(42).standard_normal(144)   # draws 0-143 cover every block

    generated = {}   # (sheet row, column letter) -> (generated value, first draw, recipe)
    for row, (first, a, b) in SIX_H.items():
        for i in range(12):
            generated[(row, COLS[3 + i])] = (a + b * z[first + i], first + i, "a + b*z")
    for row, (first, mean, sd) in STANDARDISED.items():
        x = z[first:first + 15]
        values = (x - x.mean()) / x.std(ddof=1) * sd + mean
        for i, k in enumerate(ORDER[row]):
            generated[(row, COLS[i])] = (values[k], first + k, "standardised")

    published = {}
    labels = {}
    with open(HERE / "viability_od.csv", newline="") as f:
        for rec in csv.DictReader(f):
            row = int(rec["sheet_row"])
            labels[row] = rec["Treatments"]
            for c in COLS:
                published[(row, c)] = rec[c]

    out = []
    n_ok = n_exact = 0
    worst = 0.0
    for (row, col), (g, draw, recipe) in sorted(generated.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        p = float(published[(row, col)])
        d = p - float(g)
        worst = max(worst, abs(d))
        n_ok += abs(d) <= TOL
        n_exact += d == 0
        out.append([row, labels[row], f"{col}{row}", recipe, draw, published[(row, col)], repr(float(g)),
                    "0" if d == 0 else f"{d:.2e}"])

    with open(HERE / "compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sheet_row", "Treatments", "cell", "recipe", "draw", "published", "generated", "diff"])
        w.writerows(out)

    n = len(out)
    n6 = sum(1 for r in out if r[3] == "a + b*z")
    print(f"6 h glutamate and control rows 4-27, columns G-R (a + b*z): {n6} cells")
    print(f"capsanthin / DMSO / control rows 100-127, columns D-R (standardised draws): {n - n6} cells")
    print(f"identical to the last bit: {n_exact}; largest |published - generated|: {worst:.1e}")
    print(f"{n_ok} of {n} cells reproduced by NumPy RandomState(42) (|diff| <= {TOL:g}).")
    return 0 if n_ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
