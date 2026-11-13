"""Consistency checks on Table 2 of PMC13118616 that need no random-number generator.

Run:  python checks.py      (numpy and scipy)
"""

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "archaeal_microcosm_table2.csv", encoding="utf-8")))
pre = np.array([float(r["Pre-Culture Abundances (Copies/g)"]) for r in rows])
post = np.array([float(r["Post-Culture Abundances (Copies/g)"]) for r in rows])
g = np.array([float(r["Multiple Growth"]) for r in rows])
T = np.array([float(r["Temperature (°C)"]) for r in rows])
FE = np.array([float(r["Fe3+ (mg/g)"]) for r in rows])
N = np.array([float(r["NO2− (μg/g)"]) for r in rows])
LEVELS = {"T": (T, [10, 20, 30]), "Fe": (FE, [0.2, 0.5, 0.8]), "N": (N, [0.5, 0.75, 1.0])}

print("1. Section 3.4 summaries recomputed from Table 2's 27 Multiple Growth values")
print("   paper: 30 °C 1.12 ± 0.52, 20 °C 0.67 ± 0.30, 10 °C 0.41 ± 0.17; Fe3+ 0.2/0.5/0.8: 0.35/0.94/0.91;"
      " NO2- 0.5/0.75/1.0: 0.90/0.72/0.58; highest T3Fe2N1 1.85")
for k, (x, lv) in LEVELS.items():
    print("   " + k + ": " + "; ".join(f"{v}: {g[x == v].mean():.2f} ± {g[x == v].std(ddof=1):.2f}" for v in lv))
i = int(np.argmax(g))
print(f"   highest Multiple Growth: {rows[i]['Experiment Number']} {g[i]:.2f}")


def design(terms):
    cols = [np.ones(27)]
    d = {k: [(x == v) * 1.0 for v in lv[1:]] for k, (x, lv) in LEVELS.items()}
    for t in terms:
        if "x" in t:
            a, b = t.split("x")
            cols += [p * q for p in d[a] for q in d[b]]
        else:
            cols += d[t]
    return np.column_stack(cols)


def anova(y, terms):
    def rss(ts):
        X = design(ts)
        b, *_ = np.linalg.lstsq(X, y, rcond=None)
        return ((y - X @ b) ** 2).sum(), X.shape[1]
    full, p = rss(terms)
    dfe = 27 - p
    res = []
    for t in terms:
        r, q = rss([u for u in terms if u != t])
        f = (r - full) / (p - q) / (full / dfe)
        res.append(f"{t} F={f:.2f} (p={stats.f.sf(f, p - q, dfe):.2g})")
    return ", ".join(res) + f"; residual df {dfe}"


print("\n2. ANOVA F statistics (paper, Section 3.4: temperature F = 45.32, Fe3+ F = 18.67, NO2- F = 3.21,"
      " temperature x Fe3+ F = 8.94)")
print("   recomputed from the 27 printed values (one per treatment):")
for name, y in (("Multiple Growth", g), ("log Multiple Growth", np.log(g)), ("Post-Culture", post)):
    for terms in (["T", "Fe", "N"], ["T", "Fe", "N", "TxFe"]):
        print(f"   {name}, {' + '.join(terms)}: {anova(y, terms)}")
for k, (x, lv) in LEVELS.items():
    f, p = stats.f_oneway(*[g[x == v] for v in lv])
    print(f"   Multiple Growth, one-way {k}: F={f:.2f} (p={p:.2g})")
print("   None of these reproduces the four published F values; Table 2 prints one value per treatment,"
      " so an ANOVA on the stated replicates cannot be recomputed.")

print("\n3. Multiple Growth against printed Post-Culture / printed Pre-Culture")
ratio = post / pre
same = np.isclose(np.round(ratio, 2), g)
print(f"   round(post / pre, 2) equals the printed Multiple Growth in {same.sum()} of 27 rows")
for r, q, gg in zip(rows, ratio, g):
    if not np.isclose(round(q, 2), gg):
        print(f"     {r['Experiment Number']}: printed post / printed pre = {q:.4f}, printed growth {gg:.2f}")
step = lambda v: 10 ** (np.floor(np.log10(v)) - 2)   # noqa: E731  (3 significant figures)
lo = (post - step(post) / 2) / (pre + step(pre) / 2)
hi = (post + step(post) / 2) / (pre - step(pre) / 2)
cons = (hi >= g - 0.005) & (lo <= g + 0.005)
print(f"   consistent with rounding of the two printed abundances: {cons.sum()} of 27 rows")

print("\n4. Design as described against the table")
print("   Methods (2.3): 27 treatments 'each with three replicates', plus 'three control groups'.")
print(f"   Table 2: {len(rows)} rows, one value per treatment column, no replicate values, no control rows.")

print("\n5. Pre-Culture Abundances (Methods 2.3: one sediment sample from the Yangtze River estuary)")
print(f"   mean {pre.mean():.4g}, SD {pre.std(ddof=1):.3g}, range {pre.min():.3g}-{pre.max():.3g} copies/g;"
      f" CV {pre.std(ddof=1) / pre.mean():.1%}")

print("\n6. Other tables: rngdetect screen of Table 1 and of Table 2's derived columns (screen/)")
for p in sorted((HERE / "screen").glob("*.json")):
    d = json.load(open(p))
    print(f"   {Path(d['file']).name}: {d['n_sequences']} sequences screened, {len(d['hits'])} matches")
