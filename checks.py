"""Consistency checks on Supplementary Table S1 ("Viability OD") that need no random-number
generator. Reads viability_od.csv (and figure_comparison.csv, written by make_overlays.py)."""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
COLS = [chr(c) for c in range(ord("D"), ord("R") + 1)]

rows = {}
for rec in csv.DictReader(open(HERE / "viability_od.csv", newline="")):
    rows[int(rec["sheet_row"])] = rec
time = {}
current = ""
for r in sorted(rows):
    current = rows[r]["Incubation time"] or current
    time[r] = current


def vals(r, cols=COLS):
    return np.array([float(rows[r][c]) for c in cols])


def is_round(x, places=9):
    return abs(x - round(x, places)) < 1e-12


def decimals(text):
    return len(text.split(".")[1]) if "." in text else 0


n = 0


def obs(text):
    global n
    n += 1
    print(f"{n}. {text}")


# 1. Row means and SDs are round numbers
round_rows, other = [], []
for r in rows:
    v = vals(r)
    (round_rows if is_round(v.mean()) and is_round(v.std(ddof=1)) else other).append(r)
three = [r for r in round_rows if is_round(vals(r).mean(), 3) and is_round(vals(r).std(ddof=1), 3)]
obs(f"Row means and SDs. In {len(round_rows)} of {len(rows)} rows the mean of the 15 OD values and their "
    f"sample SD (n-1) both equal a number with at most 9 decimals to within 1e-12 "
    f"({len(three)} rows have both at 3 decimals or fewer, e.g. row 4: mean "
    f"{vals(4).mean():.15f}, SD {vals(4).std(ddof=1):.15f}). Rows without round values: "
    f"{', '.join(str(r) for r in sorted(other))}.")

# 2. Number of decimals stored
short = sorted(r for r in rows if max(decimals(rows[r][c]) for c in COLS) <= 8)
obs(f"Stored precision. Rows whose 15 values have at most 8 decimals: {', '.join(map(str, short))} "
    f"(e.g. D{short[0]} = {rows[short[0]]['D']}). Every other row holds values with 15-17 significant digits, "
    f"with no rounding to a fixed number of decimals.")

# 3. 6 h treatment row and its own control row: columns G-R are linear images of each other
cors = []
for k in range(12):
    g, c = vals(4 + k, COLS[3:]), vals(16 + k, COLS[3:])
    cors.append(np.corrcoef(g, c)[0, 1])
cors_def = [np.corrcoef(vals(4 + k, COLS[:3]), vals(16 + k, COLS[:3]))[0, 1] for k in range(12)]
obs(f"6 h glutamate rows 4-15 and their controls 16-27, columns G-R: the Pearson correlation between "
    f"row G_k and row C_k is {min(cors):.12f} or higher for all 12 pairs (smallest 1 - r = "
    f"{1 - min(cors):.1e}). In columns D-F the same pairs correlate between {min(cors_def):.2f} and "
    f"{max(cors_def):.2f}.")

# 4. Columns D-F of the 6 h rows
spread = [np.ptp(vals(r, COLS[:3])) for r in range(4, 28)]
pos = [(vals(r, COLS[:3]) - vals(r).mean()) / vals(r).std(ddof=1) for r in range(4, 28)]
pos = np.concatenate(pos)
obs(f"6 h rows 4-27, columns D-F: within each row the three values lie within {max(spread):.4f} OD of each "
    f"other (median range {np.median(spread):.4f}); in units of the row's SD they all lie "
    f"{pos.min():.2f} to {pos.max():.2f} SD above the row mean. Columns G-R of the same rows span "
    f"{min(np.ptp(vals(r, COLS[3:])) for r in range(4, 28)):.4f}-{max(np.ptp(vals(r, COLS[3:])) for r in range(4, 28)):.4f} OD.")

# 5. Rows 107-127 contain the same 15 numbers up to scale and order
ref = np.sort(vals(108))
same = [r for r in range(4, 142) if 1 - np.corrcoef(np.sort(vals(r)), ref)[0, 1] < 1e-12]
c = [np.corrcoef(np.sort(vals(r)), ref)[0, 1] for r in same]
best_other = max(np.corrcoef(np.sort(vals(r)), ref)[0, 1] for r in rows if r not in same)
obs(f"Same 15 numbers in {len(same)} rows: after sorting, rows {same[0]} and {same[1]}-{same[-1]} (6 h absolute "
    f"control, and every capsanthin/DMSO/control row at 24, 48 and 72 h) are exact linear images of row 108 "
    f"(correlation of sorted values >= {min(c):.15f}). No other row of the sheet comes closer than "
    f"{best_other:.3f}.")

# 6. SD formulas that point at other rows
wrong = [r for r in rows if rows[r]["SD formula"] != f"=STDEVA(D{r}:R{r})"]
obs(f"SD column. In rows {', '.join(map(str, wrong))} (24 h combined treatments) the SD formula points at "
    f"another row: e.g. row {wrong[0]} holds '{rows[wrong[0]]['SD formula']}', so its SD shows the 48 h row's "
    f"value ({float(rows[wrong[0]]['SD']):.4f}) instead of its own ({vals(wrong[0]).std(ddof=1):.4f}).")

# 7. Sample sizes
obs("Sample size. The sheet's note says 'n=15, 3 independent experiments in quintuplicate'; Section 2.15 "
    "says 'cell viability (n = 5)' and 'Within each experiment, reaction measurements were performed in "
    "technical triplicate'; the Supplementary Figure S1-S3 captions say '(n=5)'. Every row of the sheet has "
    f"{len(COLS)} values.")

# 8. Supplementary Figure S2A significance from the file values
groups = [vals(r) for r in range(4, 28)]
df_w = sum(len(g) - 1 for g in groups)
mse = sum(((g - g.mean()) ** 2).sum() for g in groups) / df_w
sig = []
for k in range(12):
    g, c_ = vals(4 + k), vals(16 + k)
    t = (g.mean() - c_.mean()) / np.sqrt(mse * (1 / len(g) + 1 / len(c_)))
    p = 2 * stats.t.sf(abs(t), df_w)
    if p < 0.05:
        sig.append(f"{rows[4 + k]['Treatments'].split('-')[0]} (p = {p:.1e})")
obs(f"Supplementary Figure S2A marks G10, G15 and G20 with * (p < 0.05 against the DMSO controls). From the "
    f"file's values (n = 15 per row; one-way ANOVA of the 24 6 h rows, LSD comparison of each G row with its "
    f"own C row) the pairs with p < 0.05 are: {', '.join(sig)}.")

# 9. Figure comparison (written by make_overlays.py)
fc = HERE / "figure_comparison.csv"
if fc.exists():
    recs = list(csv.DictReader(open(fc, newline="")))
    parts = []
    for panel in sorted({r["panel"] for r in recs}):
        sub = [r for r in recs if r["panel"] == panel]
        mean_ok = sum(abs(float(r["mean_diff"])) <= float(r["tolerance"]) for r in sub)
        sd_ok = sum(abs(float(r["sd_diff"])) <= float(r["tolerance"]) for r in sub)
        parts.append(f"{panel}: {mean_ok} of {len(sub)} bar heights and {sd_ok} of {len(sub)} error bars")
    obs("Supplementary Figures S1 and S2 against the file (bar = row mean, error bar = row SD, read off the "
        f"raster images at +/-{float(recs[0]['tolerance']):.3f} OD): " + "; ".join(parts) + ".")
