# SYDE 383 Course Project I — Part C Specification
## Calibrating the Taylor–Sedov Constant *S* from Small-Scale Explosion Data

**Deliverable:** a single Jupyter notebook, `part_c_calibration.ipynb`, that runs top-to-bottom without errors (`Kernel → Restart & Run All`) and produces every number and figure required by Tasks C1 and C2 of the handout, plus uncertainty propagation on *S* and a combined calibrated value **S̄** to be handed off to Part D.

This document is self-contained. All data, formulas, unit conversions, cell structure, expected outputs, and sanity checks are specified below. Do not deviate from the numerical data or the SI-unit convention.

---

## 1. Dependencies and Environment Setup

Target Python ≥ 3.10. Required packages:

```
numpy >= 1.24
scipy >= 1.10        # needed for scipy.stats.linregress with intercept_stderr (scipy >= 1.6)
matplotlib >= 3.7
jupyter
```

Install with:

```bash
pip install numpy scipy matplotlib jupyter
```

Also generate a `requirements.txt` alongside the notebook containing exactly:

```
numpy>=1.24
scipy>=1.10
matplotlib>=3.7
jupyter
```

The notebook must create a `figures/` subdirectory (via `os.makedirs("figures", exist_ok=True)`) and save all figures there as PNG at `dpi=200` with `bbox_inches="tight"`, **in addition to** displaying them inline.

No other dependencies. No seaborn, no pandas (plain numpy arrays are sufficient and keep the notebook portable).

---

## 2. Physics Background (context the notebook must reflect in its markdown cells)

From Part A/B of the project (Buckingham Pi on variables R, t, E, ρ₀), the strong-point-explosion similarity law is:

$$R(t) = S \left( \frac{E\, t^2}{\rho_0} \right)^{1/5}$$

Taking log₁₀ of both sides gives the log-linearized form:

$$\log_{10} R = \underbrace{\tfrac{2}{5}}_{k_{\text{theory}}=0.4} \log_{10} t \;+\; \underbrace{\left[ \log_{10} S + \tfrac{1}{5}\log_{10}\!\left(\tfrac{E}{\rho_0}\right) \right]}_{c \text{ (intercept)}}$$

Therefore:

- **Theoretical slope:** k = 2/5 = 0.4 exactly. The fitted slope of each dataset must be compared against this.
- **Extraction of S from the fitted intercept c:**

$$S = 10^{\,c} \left( \frac{\rho_0}{E} \right)^{1/5}$$

- **Uncertainty propagation** (the intercept → S map is exponential, hence "strongly nonlinear"; this satisfies Objective 4 of the handout). By first-order propagation of the intercept standard error σ_c:

$$\sigma_S = \ln(10) \cdot S \cdot \sigma_c$$

(E and ρ₀ are treated as exact for this part; state this assumption explicitly in a markdown cell.)

---

## 3. Data (hardcode exactly; do not read from external files)

**All fitting must be done in SI units** (metres, seconds, kg/m³) per the handout's instruction "SI units throughout." Convert at data-definition time, not at plot time.

### Dataset 1 — Capacitor spark discharge
- E = 100.0 J (from ½CV² with C = 2.0 μF, V = 10 kV)
- ρ₀ = 1.20 kg/m³
- Time given in **microseconds** → multiply by 1e-6 to get seconds.
- Radius given in **millimetres** → multiply by 1e-3 to get metres.

| Frame | t (μs) | R (mm) |
|---|---|---|
| 1 | 2 | 12.7 |
| 2 | 3 | 15.6 |
| 3 | 4 | 17.7 |
| 4 | 5 | 18.8 |
| 5 | 7 | 20.9 |
| 6 | 10 | 26.0 |
| 7 | 14 | 27.9 |
| 8 | 20 | 31.7 |
| 9 | 28 | 37.9 |
| 10 | 40 | 41.3 |

### Dataset 2 — Firecracker
- E = 3800.0 J (1.0 g flash powder × 3.8 kJ/g)
- ρ₀ = 1.19 kg/m³
- Time given in **microseconds** → ×1e-6 → seconds.
- Radius given in **centimetres** → ×1e-2 → metres.

| Frame | t (μs) | R (cm) |
|---|---|---|
| 1 | 25 | 7.1 |
| 2 | 40 | 9.0 |
| 3 | 60 | 10.5 |
| 4 | 90 | 11.9 |
| 5 | 130 | 13.7 |
| 6 | 190 | 17.0 |
| 7 | 280 | 19.6 |
| 8 | 400 | 23.7 |
| 9 | 550 | 25.5 |
| 10 | 750 | 28.5 |

---

## 4. Fitting Method (Task C1)

For each dataset independently:

1. Compute `x = np.log10(t_SI)` and `y = np.log10(R_SI)`.
2. Perform an **ordinary unweighted linear least-squares fit** of y on x. Use `scipy.stats.linregress(x, y)`, which returns `slope`, `intercept`, `stderr` (slope SE), and `intercept_stderr`.
3. Also report R² (`rvalue**2`) as a fit-quality indicator.
4. **Consistency test with theory:** compute z = |k_fit − 0.4| / σ_k. Print a statement of the form: "Fitted slope k = X.XXXX ± X.XXXX; theoretical k = 0.4000; |Δ| = X.Xσ → consistent/inconsistent at the 2σ level." Consistent means z ≤ 2.

**Fallback (include as a commented-out alternative in the same cell, for robustness on old scipy):** the analytic OLS formulas —

```
n = len(x); Sxx = sum((x - x̄)²)
k = Σ(x−x̄)(y−ȳ) / Sxx ;  c = ȳ − k·x̄
residuals r = y − (k·x + c) ;  s² = Σr² / (n − 2)
σ_k = sqrt(s²/Sxx) ;  σ_c = sqrt(s² · (1/n + x̄²/Sxx))
```

Report every fitted quantity to **4 significant figures**.

---

## 5. Extraction of S, σ_S, and S̄ (Task C2 + handoff to Part D)

For each dataset:

```
S      = 10**c * (rho0 / E)**(1/5)
sigma_S = np.log(10) * S * sigma_c
```

Print `S_spark ± σ_S_spark` and `S_firecracker ± σ_S_firecracker` (4 sig figs).

Then compute the **combined calibrated value S̄** two ways and print both:

1. **Inverse-variance weighted mean (primary — use this as S̄ for Part D):**
   - `w_i = 1/σ_Si²`; `S̄ = Σ(w_i·S_i)/Σw_i`; `σ_S̄ = 1/sqrt(Σw_i)`
2. **Simple arithmetic mean** with half-range as a crude spread, for comparison.

End with a clearly delimited "HANDOFF TO PART D" printed block containing S̄ ± σ_S̄ and a one-line reminder of the Part D formula it plugs into: `E = ρ₀ R⁵ / (S̄⁵ t²)`.

---

## 6. Notebook Structure (cell-by-cell)

Build the notebook with exactly this sequence. Cells marked **[MD]** are markdown; **[PY]** are code.

1. **[MD] Title cell** — project title, "Part C: Calibrating S with small-scale explosions," team/course line placeholders, one-paragraph summary of the strategy (known E → intercept hands you S).
2. **[MD] Theory recap** — the equations from §2 of this spec, rendered in LaTeX, including the slope/intercept interpretation and the S and σ_S formulas.
3. **[PY] Imports & config** — numpy, scipy.stats, matplotlib.pyplot, os; create `figures/`; set `plt.rcParams` for readable defaults (font size ≥ 11, `figure.dpi = 110` for inline display).
4. **[PY] Data definition** — both datasets as numpy arrays in raw units, immediately converted to SI, with E and ρ₀ constants. Include inline comments stating each unit conversion.
5. **[PY] Fit function** — a single reusable function `fit_loglog(t, R)` returning a dict with slope, slope SE, intercept, intercept SE, R², and the log-arrays. Include the analytic-formula fallback as comments.
6. **[PY] Fit spark dataset** — run fit, print full results block including the 2σ slope-consistency statement.
7. **[PY] Fit firecracker dataset** — same.
8. **[PY] Figure 1: spark log-log plot** — data as scatter (circles), fitted line evaluated over the data's x-range (solid), plus a dashed **reference line of slope exactly 0.4** anchored at the data centroid, so slope agreement is visible. Axis labels: `log₁₀(t / s)` and `log₁₀(R / m)`. Title includes fitted k ± σ_k. Legend. Save as `figures/spark_loglog.png`.
9. **[PY] Figure 2: firecracker log-log plot** — identical structure. Save as `figures/firecracker_loglog.png`.
10. **[PY] Figure 3: combined plot** — both datasets and both fit lines on one set of axes, distinct colors/markers, legend identifying each experiment with its E. Purpose (state in the title or an adjacent markdown cell): the two parallel lines of slope ≈ 0.4 at different intercepts are the visual demonstration of self-similarity across energy scales. Save as `figures/combined_loglog.png`.
11. **[PY] Extract S** — S and σ_S for both datasets per §5; print results.
12. **[PY] Combined S̄** — weighted and simple means per §5; print the HANDOFF TO PART D block.
13. **[PY] Summary table** — print a formatted text table with rows [spark, firecracker] and columns [k ± σ_k, c ± σ_c, R², S ± σ_S], followed by the S̄ row.
14. **[MD] Answers to Task C1/C2 questions** — written prose answering: (a) What is the slope of the fitting and is it consistent with the theoretical k = 2/5? (Answer with the actual fitted numbers and the σ-level comparison.) (b) Report S_spark, S_firecracker, and S̄ with uncertainties. (c) One short paragraph on why the intercepts differ while the slopes agree (different E and ρ₀ shift c; the exponent is universal). Leave the specific numbers as text the agent fills in from the executed outputs — they must match the printed values exactly.

---

## 7. Expected Results & Sanity Checks (the agent must verify these after execution)

The teaching-team datasets are consistent with S ≈ 1, so the notebook is wrong if it falls outside these bands:

- **Fitted slopes:** both k_spark and k_firecracker must land in **0.36–0.44**, and each should be consistent with 0.4 within 2σ.
- **R²:** both fits should exceed **0.99**.
- **S values:** both S_spark and S_firecracker must land in **0.90–1.10**. (Quick check: for the spark, t = 2 μs with R = 12.7 mm gives (E t²/ρ₀)^(1/5) = (100 × (2e-6)² / 1.2)^0.2 ≈ 0.0127 m, i.e., S ≈ 1.00.)
- **S̄:** in 0.90–1.10 with σ_S̄ smaller than either individual σ_S.
- If any check fails, the most likely bugs are: forgotten unit conversion (μs→s, mm→m, cm→m), log base e instead of base 10, or swapped ρ₀/E in the S formula. Fix and re-run; do not proceed with out-of-band values.

---

## 8. Style and Precision Requirements

- SI units in every computation, axis, and printed result. Axis labels must show units as `log₁₀(t / s)`, `log₁₀(R / m)`.
- 4 significant figures on all reported quantities; uncertainties to 2 significant figures are acceptable in prose but print 4 in the summary table.
- Every code cell ≤ ~40 lines; prefer the reusable fit function over duplicated code.
- No interactive widgets, no `input()`, no network access, no file reads. The notebook must be fully deterministic and reproducible.
- Random seeds are irrelevant (no randomness anywhere).
- Final deliverables: `part_c_calibration.ipynb`, `requirements.txt`, and the three PNGs in `figures/`.
