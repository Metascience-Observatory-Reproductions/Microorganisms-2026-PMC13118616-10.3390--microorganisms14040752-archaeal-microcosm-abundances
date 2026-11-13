"""Regenerate Table 2 of PMC13118616 from np.random.seed(42).

Paper: "Latitudinal Variation in Estuarine Archaeal Biogeography: Deterministic vs. Stochastic
Assembly Processes and Network Stability Across China's Coastal Ecosystems",
Microorganisms 2026, 14(4), 752. https://doi.org/10.3390/microorganisms14040752

Table 2 (transcribed in archaeal_microcosm_table2.csv) lists 27 microcosm treatments
(3 temperatures x 3 Fe3+ levels x 3 NO2- levels). One NumPy program, seeded once, regenerates
its three measured columns:
  - Pre-Culture Abundances  = np.random.normal(1.5e7, 1.5e6, 27)            (stream positions 0-26)
  - Multiple Growth         = expected(T, Fe, N) * np.random.normal(1, 0.08, 27)   (positions 27-53)
  - Post-Culture Abundances = Pre-Culture (unrounded) * Multiple Growth (unrounded)
Abundances are printed to 3 significant figures (e.g. 1.57 x 10^7), Multiple Growth to 2 decimals.

Run:  python replay.py      (needs only numpy; exits non-zero if any cell fails to reproduce)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# --- the generating recipe ---------------------------------------------------------------
# rows are in Table 2 order: T1Fe1N1, T1Fe1N2, ..., T3Fe3N3 (temperature slowest, nitrite fastest)
TEMP = [10, 20, 30]
FE = [0.2, 0.5, 0.8]
NO2 = [0.5, 0.75, 1.0]
T_EFF = {10: 0.6, 20: 1.0, 30: 1.4}          # rises linearly with temperature
FE_EFF = {0.2: 0.6, 0.5: 1.4, 0.8: 1.4}      # equal at 0.5 and 0.8 mg/g ("saturation")
N_EFF = {0.5: 1.1, 0.75: 0.9, 1.0: 0.7}      # falls linearly with nitrite
SYNERGY = 1.25                               # 30 °C with Fe3+ >= 0.5 mg/g
SCALE = 1 / 1.5                              # overall constant; see README, Technical notes

design = [(t, f, n) for t in TEMP for f in FE for n in NO2]
expected = np.array([SCALE * T_EFF[t] * FE_EFF[f] * N_EFF[n] * (SYNERGY if t == 30 and f >= 0.5 else 1.0)
                     for t, f, n in design])


def generate(seed=42, noise_sd=0.08, synergy_on=True):
    np.random.seed(seed)
    pre = np.random.normal(1.5e7, 1.5e6, 27)                  # stream positions 0-26
    noise = np.random.normal(1, noise_sd, 27)                 # stream positions 27-53
    exp_ = expected if synergy_on else expected / np.array(
        [SYNERGY if t == 30 and f >= 0.5 else 1.0 for t, f, n in design])
    growth = exp_ * noise
    post = pre * growth
    return pre, post, growth


def sci3(v):
    """Printed form of an abundance: 3 significant figures, e.g. 15745071.2 -> '1.57e7'."""
    m, e = f"{v:.2e}".split("e")
    return f"{m}e{int(e)}"


def fix2(v):
    return f"{v:.2f}"


COLS = [("Pre-Culture Abundances (Copies/g)", sci3), ("Post-Culture Abundances (Copies/g)", sci3),
        ("Multiple Growth", fix2)]
ID_COLS = ["Experiment Number", "Temperature (°C)", "Fe3+ (mg/g)", "NO2− (μg/g)"]


def count(rows, gens):
    return sum(r[c] == fmt(g[i]) for (c, fmt), g in zip(COLS, gens) for i, r in enumerate(rows))


rows = list(csv.DictReader(open(HERE / "archaeal_microcosm_table2.csv", encoding="utf-8")))
assert [(float(r["Temperature (°C)"]), float(r["Fe3+ (mg/g)"]), float(r["NO2− (μg/g)"])) for r in rows] == \
       [(float(t), f, n) for t, f, n in design], "row order differs from the design"

pre, post, growth = generate()
gens = (pre, post, growth)

out, tally = [], {c: 0 for c, _ in COLS}
for i, r in enumerate(rows):
    rec = {k: r[k] for k in ID_COLS}
    for (c, fmt), g in zip(COLS, gens):
        gv = float(g[i])
        d = float(r[c]) - gv
        rec[f"{c}_published"] = r[c]
        rec[f"{c}_generated"] = repr(gv)
        rec[f"{c}_diff"] = "0" if d == 0 else f"{d:.2e}"
        tally[c] += r[c] == fmt(gv)
    out.append(rec)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

for c, _ in COLS:
    print(f"{c}: {tally[c]} of {len(rows)} cells reproduced at the printed precision")

# sensitivity: the same program with nearby settings (shows the recipe is not loose)
print("\nsensitivity (cells of 81 reproduced):")
for sd in (0.078, 0.079, 0.081, 0.082):
    print(f"  noise sd {sd}: {count(rows, generate(noise_sd=sd))}")
print(f"  no 30 °C x Fe3+ synergy factor: {count(rows, generate(synergy_on=False))}")
for s in (41, 43):
    print(f"  seed {s}: {count(rows, generate(seed=s))}")

ok, n = sum(tally.values()), 3 * len(rows)
print(f"\n{ok} of {n} published Table 2 cells reproduced exactly (27 pre-culture, 27 post-culture, "
      f"27 growth values).")
sys.exit(0 if ok == n else 1)
