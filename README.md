# Reproducing data in "Latitudinal Variation in Estuarine Archaeal Biogeography: Deterministic vs. Stochastic Assembly Processes and Network Stability Across China’s Coastal Ecosystems" with a random number generator

**Summary**

- All 81 numeric cells of Table 2 (27 Pre-Culture Abundances, 27 Post-Culture Abundances, 27 Multiple Growth values) are reproduced exactly at their printed precision by one NumPy program seeded once with `np.random.seed(42)`.
- The recipe: Pre-Culture = `normal(1.5e7, 1.5e6)`; Multiple Growth = a fixed expected value for each treatment × `normal(1, 0.08)`; Post-Culture = Pre-Culture × Multiple Growth (unrounded values).
- The paper presents Table 2 as the outcome of "controlled laboratory experiments" quantified by qPCR, "each with three replicates". It does not say the values were simulated, and Table 2 holds one value per treatment.
- The group means ± SD that Section 3.4 reports for Multiple Growth equal those of the 27 printed values; the four ANOVA F statistics in the same section do not.

## Paper

Yingpai Liu, Guoqing Lv, Zeyu Zhang, Ziyan Fu, Guo Yuan, Jiale Ding, Shuhan Wang, Yingjie Ma, Yaqi Song, Xiaoshuang Zhao, Mao Ye, Yonghui Wang, Zongxiao Zhang. "Latitudinal Variation in Estuarine Archaeal Biogeography: Deterministic vs. Stochastic Assembly Processes and Network Stability Across China’s Coastal Ecosystems". *Microorganisms* 2026, 14(4), 752.
DOI: [10.3390/microorganisms14040752](https://doi.org/10.3390/microorganisms14040752) · Europe PMC: [PMC13118616](https://europepmc.org/article/PMC/PMC13118616)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table

Table 2 lists the 27 treatments of a microcosm experiment (3 temperatures × 3 Fe<sup>3+</sup> levels × 3 NO<sub>2</sub><sup>−</sup> levels). Its caption is "The combination of controlled laboratory experiments and effects on archaeal richness." Section 2.3 (Microcosm Experiments) describes it:

- "A total of 27 treatment combinations were established, each with three replicates"
- "Following incubation, archaeal 16S rRNA gene copy numbers were quantified by quantitative PCR to assess the potential effects of key environmental factors on archaeal communities."

Section 3.4 introduces the table: "we further validated their potential effects through controlled laboratory experiments (Table 2)". The Data Availability Statement says "Other data are available from the corresponding author upon reasonable request." Table 2 has one Pre-Culture, one Post-Culture and one Multiple Growth value per treatment, and no replicate or control rows. The text does not describe any of the values as simulated.

## Finding

One program, seeded once, regenerates the three numeric columns (`replay.py`; an R version is in `replay.R`):

```python
import numpy as np
np.random.seed(42)
pre    = np.random.normal(1.5e7, 1.5e6, 27)       # Pre-Culture Abundances
noise  = np.random.normal(1, 0.08, 27)
growth = expected * noise                          # Multiple Growth
post   = pre * growth                              # Post-Culture Abundances
```

- Rows are in the table's order (temperature slowest, nitrite fastest). Abundances are printed to 3 significant figures, Multiple Growth to 2 decimals.
- Pre-Culture uses stream positions 0–26 and the noise uses positions 27–53 of the same stream.
- `expected` depends only on the treatment: `(T_eff × Fe_eff × NO2_eff × synergy) / 1.5`, with `T_eff` = 0.6, 1.0, 1.4 for 10, 20, 30 °C; `Fe_eff` = 0.6, 1.4, 1.4 for 0.2, 0.5, 0.8 mg/g; `NO2_eff` = 1.1, 0.9, 0.7 for 0.5, 0.75, 1.0 μg/g; and `synergy` = 1.25 at 30 °C with Fe<sup>3+</sup> ≥ 0.5 mg/g, otherwise 1. Equivalent parametrisations may exist (a constant can move between factors); this one reproduces every printed value.
- Post-Culture is the product of the unrounded Pre-Culture and Multiple Growth values. It is not the product of the printed values.
- The paper does not say that any Table 2 value was simulated or generated.

`python replay.py` regenerates all cells, writes `compare.csv` and ends with:

```
81 of 81 published Table 2 cells reproduced exactly (27 pre-culture, 27 post-culture, 27 growth values).
```

`Rscript replay.R` ends with `81 of 81 published Table 2 cells reproduced exactly in R (NumPy's seed-42 stream, rebuilt by hand).`

## Published vs generated values

<table>
<thead>
<tr><th rowspan="2">Experiment Number</th><th rowspan="2">Temp. (°C)</th><th rowspan="2">Fe<sup>3+</sup> (mg/g)</th><th rowspan="2">NO<sub>2</sub><sup>−</sup> (μg/g)</th><th colspan="2">Pre-Culture Abundances (Copies/g)</th><th colspan="2">Post-Culture Abundances (Copies/g)</th><th colspan="2">Multiple Growth</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
</thead>
<tbody>
<tr><td>T1Fe1N1</td><td>10.00</td><td>0.20</td><td>0.50</td><td>1.57 × 10<sup>7</sup></td><td>1.57 × 10<sup>7</sup></td><td>4.28 × 10<sup>6</sup></td><td>4.28 × 10<sup>6</sup></td><td>0.27</td><td>0.27</td></tr>
<tr><td>T1Fe1N2</td><td>10.00</td><td>0.20</td><td>0.75</td><td>1.48 × 10<sup>7</sup></td><td>1.48 × 10<sup>7</sup></td><td>3.04 × 10<sup>6</sup></td><td>3.04 × 10<sup>6</sup></td><td>0.21</td><td>0.21</td></tr>
<tr><td>T1Fe1N3</td><td>10.00</td><td>0.20</td><td>1.00</td><td>1.60 × 10<sup>7</sup></td><td>1.60 × 10<sup>7</sup></td><td>2.62 × 10<sup>6</sup></td><td>2.62 × 10<sup>6</sup></td><td>0.16</td><td>0.16</td></tr>
<tr><td>T1Fe2N1</td><td>10.00</td><td>0.50</td><td>0.50</td><td>1.73 × 10<sup>7</sup></td><td>1.73 × 10<sup>7</sup></td><td>1.01 × 10<sup>7</sup></td><td>1.01 × 10<sup>7</sup></td><td>0.59</td><td>0.59</td></tr>
<tr><td>T1Fe2N2</td><td>10.00</td><td>0.50</td><td>0.75</td><td>1.46 × 10<sup>7</sup></td><td>1.46 × 10<sup>7</sup></td><td>8.48 × 10<sup>6</sup></td><td>8.48 × 10<sup>6</sup></td><td>0.58</td><td>0.58</td></tr>
<tr><td colspan="10">… 19 more rows in <code>compare.csv</code> …</td></tr>
<tr><td>T3Fe3N1</td><td>30.00</td><td>0.80</td><td>0.50</td><td>1.42 × 10<sup>7</sup></td><td>1.42 × 10<sup>7</sup></td><td>2.47 × 10<sup>7</sup></td><td>2.47 × 10<sup>7</sup></td><td>1.74</td><td>1.74</td></tr>
<tr><td>T3Fe3N2</td><td>30.00</td><td>0.80</td><td>0.75</td><td>1.52 × 10<sup>7</sup></td><td>1.52 × 10<sup>7</sup></td><td>2.11 × 10<sup>7</sup></td><td>2.11 × 10<sup>7</sup></td><td>1.39</td><td>1.39</td></tr>
<tr><td>T3Fe3N3</td><td>30.00</td><td>0.80</td><td>1.00</td><td>1.33 × 10<sup>7</sup></td><td>1.33 × 10<sup>7</sup></td><td>1.59 × 10<sup>7</sup></td><td>1.59 × 10<sup>7</sup></td><td>1.20</td><td>1.20</td></tr>
</tbody>
</table>

Generated values are rounded as printed. `compare.csv` holds all 27 rows, the exact generated values and the differences.

## Supporting observations (`python checks.py`)

1. **Section 3.4 summaries equal the printed values.** Means ± SD of the 27 Multiple Growth values: 30 °C 1.12 ± 0.52, 20 °C 0.67 ± 0.30, 10 °C 0.41 ± 0.17; Fe<sup>3+</sup> 0.2/0.5/0.8 mg/g 0.35/0.94/0.91; NO<sub>2</sub><sup>−</sup> 0.5/0.75/1.0 μg/g 0.90/0.72/0.58; highest value T3Fe2N1, 1.85. All equal the figures in the text, so those summaries are consistent with having been computed from the 27 printed values rather than from replicates.
2. **The ANOVA statistics are not recovered.** The text reports F = 45.32 (temperature), 18.67 (Fe<sup>3+</sup>), 3.21 (NO<sub>2</sub><sup>−</sup>) and 8.94 (temperature × Fe<sup>3+</sup>). Additive and interaction models on Multiple Growth, log Multiple Growth and Post-Culture, and one-way tests, give other values (for example temperature F = 36.48, Fe<sup>3+</sup> F = 30.53, NO<sub>2</sub><sup>−</sup> F = 7.26 in the additive model). With one value per treatment the original analysis cannot be repeated.
3. **Multiple Growth against the printed abundances.** round(printed Post / printed Pre, 2) equals the printed Multiple Growth in 21 of 27 rows; all 27 are consistent with the rounding of the two printed abundances.
4. **Design against table.** Section 2.3 states three replicates per treatment plus three control groups. Table 2 has 27 rows and no replicate or control values.
5. **Pre-Culture spread.** The samples come from one Yangtze River estuary sediment (Section 2.3). The 27 Pre-Culture values have mean 1.472 × 10<sup>7</sup>, SD 1.42 × 10<sup>6</sup> (CV 9.6%), range 1.21–1.74 × 10<sup>7</sup> copies/g.
6. **Sensitivity of the recipe** (printed by `replay.py`, cells of 81 reproduced): noise SD 0.078, 0.079, 0.081, 0.082 give 65, 72, 70, 67; dropping the 30 °C synergy factor gives 69; seeds 41 and 43 give 4 and 3.
7. **Other table.** `rngdetect screen` of Table 1 (47 sequences of sediment characteristics) and of Table 2's printed Post-Culture mantissas and Multiple Growth values found no further matches (`screen/`).

## Not explained

- The `expected` values per treatment were found by fitting; the paper gives no model. Why the printed Multiple Growth values follow a fixed treatment pattern times seeded noise is not explained.
- Table 2's first four columns (design factors) are not random.
- Table 1 and the sequencing results are not covered by this reproduction; the screen found nothing in Table 1.
- The paper's ANOVA F statistics (observation 2) are not recovered from any version of the data tried.

## Open checks

- Raw qPCR data, the three replicates and the control groups are not public. Whether they exist and match Table 2 is unknown.
- Whether Table 2 was a placeholder, or the values were generated for another purpose, cannot be told from the paper.
- Table 2 was transcribed from the article XML; it was not checked against the typeset PDF page.
- No earlier version of the work (thesis, preprint) was searched for.

## Technical notes

- `np.random.seed(42)` initialises NumPy's legacy Mersenne Twister; `normal` uses the polar Box–Muller method, which turns two uniform draws into two normals and caches one. The first `normal(…, 27)` call uses 14 pairs and leaves the 28th normal cached, so the second call starts with that cached value. Both calls are consecutive stream positions 0–26 and 27–53 of one `numpy_legacy:normal:even` stream.
- R's `set.seed()` scrambles the seed, so `replay.R` builds NumPy's seed-42 Mersenne Twister state and Box–Muller by hand in base R.
- `diff` in `compare.csv` is published − generated, where the published value is the printed (rounded) number.

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, 2026-11-08).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table 2, column 'Pre-Culture Abundances(Copies/g)' | `np.random.seed(42)`, then `np.random.normal(1.5, 0.15, 27)` | — | 0–26 | 27 of 27 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `archaeal_microcosm_table2.csv` | Table 2 as published, transcribed with the paper's column names |
| `replay.py` | regenerates the 81 cells with NumPy only, writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | summaries, ANOVA and ratio checks that need no generator |
| `compare.csv` | published, generated and difference for every cell |
| `screen/` | `rngdetect screen` inputs and outputs for Table 1 and Table 2's derived columns |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding statement). "This work was supported by the National Natural Science Foundation of China Joint Fund for Young Scholars (Xinjiang) (U25A7014), the Natural Science Foundation of Xinjiang Uygur Autonomous Region (2025D01B68). And was jointly supported by the Doctoral Research Foundation of Xinjiang Normal University (XJNUZBS2423), and Tianchi Talents (Xinjiang) Plan Project (Young Doctor)."
