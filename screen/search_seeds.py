"""Search for the rows that replay.py does not reproduce, in more NumPy streams than seed 42.

1. Rows 28-99 and 128-141 (all 15 values): each row's sorted values are compared with every
   window of 15 consecutive draws (sorted) at positions 0-2999 of five NumPy streams, for seeds
   0-2000 and 18 other common seeds. A row built from those draws by any linear map and any
   reordering (as rows 100-127 are) gives correlation 1 to ~1e-15; the threshold is 1 - 1e-12.
2. Columns D-F of the 6 h rows 4-27: each row's three values are compared with every window of
   3 consecutive draws (any linear map, same order) at positions 0-49999 of seed 42's normal and
   uniform streams; threshold: residual below 1e-12.
Writes search_seeds_result.txt next to this script.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

HERE = Path(__file__).resolve().parent
COLS = [chr(c) for c in range(ord("D"), ord("R") + 1)]
rows = {int(r["sheet_row"]): r for r in csv.DictReader(open(HERE.parent / "viability_od.csv"))}
out = []

targets = [r for r in rows if not (4 <= r <= 27 or 100 <= r <= 127)]
Y = np.array([np.sort([float(rows[r][c]) for c in COLS]) for r in targets])
Yc = Y - Y.mean(1, keepdims=True)
Yn = Yc / np.linalg.norm(Yc, axis=1, keepdims=True)
N = 3000
seeds = list(range(0, 2001)) + [2020, 2021, 2022, 2023, 2024, 2025, 2026, 12345, 123456, 1234, 4321,
                                 31415, 99999, 777, 666, 888, 999, 100000]


def streams(seed):
    yield "RandomState.standard_normal", np.random.RandomState(seed).standard_normal(N)
    yield "RandomState.random_sample", np.random.RandomState(seed).random_sample(N)
    yield "default_rng.standard_normal", np.random.default_rng(seed).standard_normal(N)
    yield "default_rng.random", np.random.default_rng(seed).random(N)
    yield "Generator(MT19937).standard_normal", np.random.Generator(np.random.MT19937(seed)).standard_normal(N)


hits = 0
for seed in seeds:
    for name, z in streams(seed):
        W = np.sort(sliding_window_view(z, 15), axis=1)
        Wc = W - W.mean(1, keepdims=True)
        Wn = Wc / np.linalg.norm(Wc, axis=1, keepdims=True)
        for o, j in np.argwhere(Wn @ Yn.T > 1 - 1e-12):
            hits += 1
            out.append(f"HIT seed {seed} {name} draws {o}-{o + 14} row {targets[j]}")
out.append(f"Part 1: {len(targets)} rows x {len(seeds)} seeds x 5 streams x {N - 14} windows: {hits} hits")

hits = 0
for name, z in (("normal", np.random.RandomState(42).standard_normal(50000)),
                ("uniform", np.random.RandomState(42).random_sample(50000))):
    W = sliding_window_view(z, 3)
    X = W - W.mean(1, keepdims=True)
    XX = (X * X).sum(1)
    for r in range(4, 28):
        y = np.array([float(rows[r][c]) for c in COLS[:3]])
        yc = y - y.mean()
        b = (X @ yc) / XX
        m = np.abs(yc - b[:, None] * X).max(1)
        for o in np.where(m < 1e-12)[0]:
            hits += 1
            out.append(f"HIT D-F row {r} seed 42 {name} draws {o}-{o + 2}")
out.append(f"Part 2: 24 rows x 2 streams x 49998 windows: {hits} hits")
(HERE / "search_seeds_result.txt").write_text("\n".join(out) + "\n")
print("\n".join(out[-2:]))
