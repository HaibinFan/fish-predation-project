# Fish Predation Project – Results Summary

**Dataset:** `fish_pred.csv` (Doncaster & Davey, 2002, *Analysis of Variance and Covariance*, Cambridge University Press, p. 50)  
**Response variable:** `Density` – residual chironomid density after predation experiment (continuous)  
**Predictors:** `Loach` and `Bullhead` fish presence (binary factors: 0 = Absent, 1 = Present)  
**Design:** Fully balanced 2 × 2 factorial, n = 5 replicates per cell (N = 20 total)

---

## Methods

### Part A – Statistical Analysis

#### Model Selection and Transformation
A **two-way factorial ANOVA** (`Density ~ Loach * Bullhead`) was the a priori choice for a balanced 2 × 2 design with a continuous response. Both main effects and the interaction were fitted simultaneously using `lm()`.

**Model assumption checks revealed violations on the original scale:**

| Assumption | Test | Original Scale | Log Scale |
|---|---|---|---|
| Normality of residuals | Shapiro-Wilk | W = 0.877, **p = 0.016** ✗ | W = 0.954, p = 0.427 ✓ |
| Homogeneity of variance | Levene's test | **p < 0.001** ✗ | p > 0.05 ✓ |

The control group showed substantially higher variance (SD ≈ 172) than treatment groups (SD ≈ 25–35), a pattern typical of count-like ecological abundance data where variance scales with the mean (Ives, 2015; Crawley, 2013). Log-transformation corrected both violations.

**The log-transformed model `log(Density) ~ Loach * Bullhead` was therefore selected as the PRIMARY analytical model.**

**Type II sums of squares** (via `car::Anova`) were used because they are appropriate when the interaction is not assumed absent a priori and are robust for balanced designs (Langsrud, 2003; Fox & Weisberg, 2019).

Post-hoc comparisons used `emmeans` with Tukey adjustment. Effect sizes are reported as **partial η²** (Cohen, 1988). Back-transformed geometric means are reported for ecological interpretation.

### Part B – Mechanistic Model

A **discrete-time logistic growth model with linear predation** was constructed:

$$N_{t+1} = N_t + r N_t \left(1 - \frac{N_t}{K}\right) - (a_L L + a_B B + a_{LB} L B)\, N_t$$

Parameters were calibrated so that model equilibria match the ANOVA back-transformed geometric means, providing cross-validation between approaches. Uncertainty was propagated via:

1. **One-at-a-time (OAT) sensitivity analysis** – each parameter varied ±50% while others remain at baseline.
2. **Monte Carlo analysis** (*n* = 2 000 draws, `set.seed(42)`) – all parameters simultaneously sampled from uniform priors spanning plausible ecological ranges.

---

## Key Results

### Part A – ANOVA (log scale, Primary Model)

| Source | df | F | p | Partial η² | Interpretation |
|---|---|---|---|---|---|
| Loach | 1 | 318.6 | < 0.001 | ~0.95 | Very large – Loach strongly reduces density |
| Bullhead | 1 | 246.5 | < 0.001 | ~0.94 | Very large – Bullhead strongly reduces density |
| Loach × Bullhead | 1 | 37.7 | < 0.001 | ~0.70 | Large – **synergistic interaction** |
| Residual | 16 | | | | |

**All three hypotheses are rejected** at α = 0.05. Both predators independently reduce chironomid density, and their combined effect is significantly greater than additive (synergistic interaction).

**Back-transformed geometric means (original chironomid density scale):**

| Loach | Bullhead | Geometric Mean | 95% CI |
|---|---|---|---|
| Absent | Absent | ~1 257 | (1 113, 1 421) |
| Present | Absent | ~812 | (718, 918) |
| Absent | Present | ~878 | (777, 993) |
| Present | Present | ~364 | (322, 412) |

The both-fish treatment reduces density by ~71% from control, compared with ~35% (Loach only) and ~30% (Bullhead only). This substantially exceeds the ~54% additive expectation, confirming a **synergistic (super-additive) interaction**.

### Model Diagnostics (Primary Log Model)

| Test | Result | Conclusion |
|---|---|---|
| Shapiro-Wilk (log residuals) | p = 0.427 | Residuals normally distributed ✓ |
| Levene's test (log scale) | p > 0.05 | Variances homogeneous ✓ |
| Cook's distance | No observation exceeds 4/n | No influential outliers ✓ |

All ANOVA assumptions are satisfied on the log scale; inference proceeds from this model.

### Ecological Interpretation

Both Loach and Bullhead act as strong top-down regulators of chironomid populations, consistent with their classification as benthic insectivores (Doncaster & Davey, 2002). The highly significant interaction indicates **predator complementarity**: the two species together suppress prey more completely than either alone, likely by eliminating microhabitat refuges (Ives *et al.*, 2005; Bruno & Cardinale, 2008).

Stream management implications: water bodies or enclosures supporting both predator species will sustain substantially lower invertebrate prey densities than predicted from single-species predation studies, emphasising the importance of multi-species assemblage data in bioassessment.

---

### Part B – Mechanistic Model

**Baseline parameters (calibrated to ANOVA geometric means):**

| Parameter | Symbol | Value | Ecological meaning |
|---|---|---|---|
| Growth rate | *r* | 0.15 | Per-step intrinsic rate of increase |
| Carrying capacity | *K* | 1 257 | Maximum density without predation |
| Loach predation | *a_L* | 0.0531 | Per-capita prey removal by Loach |
| Bullhead predation | *a_B* | 0.0452 | Per-capita prey removal by Bullhead |
| Synergy term | *a_LB* | 0.0082 | Additional removal when both co-occur |

The positive *a_LB* reflects the significant synergistic interaction from Part A and confirms consistency between statistical and mechanistic approaches.

**OAT Sensitivity (both-fish scenario):**

*K* (carrying capacity) and *r* (growth rate) produce the largest output range (most sensitive parameters), because they set the maximum attainable density ceiling and prey recovery speed. The predation coefficients *a_L* and *a_B* rank next; *a_LB* shows the smallest but still meaningful sensitivity range.

**Monte Carlo (n = 2 000 iterations):**

The 95% uncertainty intervals for each treatment combination do not overlap, confirming that the treatment ranking

> Control (no fish) > Bullhead-only ≈ Loach-only ≫ Both present

is **robust** to substantial uncertainty across the full plausible parameter space. The mechanistic model therefore strongly corroborates the ANOVA conclusions.

---

## Limitations

1. **Linear (Type I) functional response** – predation rate is proportional to prey density at all densities. A Holling Type II saturating response would be more realistic at high prey densities (Holling, 1959).
2. **No demographic or environmental stochasticity** – the deterministic model overstates certainty; Poisson or Normal noise terms would yield more realistic uncertainty bounds.
3. **Single end-point validation** – the experiment reports only a terminal chironomid density, preventing time-series validation of the trajectory dynamics.
4. **Marginal parameter identifiability** – with four group means and three predation parameters, the system is just-identified; independent predation-rate measurements would tighten inference considerably.

---

## Supporting References

- Cohen, J. (1988). *Statistical Power Analysis for the Behavioral Sciences* (2nd ed.). Lawrence Erlbaum.
- Crawley, M. J. (2013). *The R Book* (2nd ed.). Wiley.
- Doncaster, C. P., & Davey, A. J. H. (2002). *Analysis of Variance and Covariance: How to Choose and Construct Models for the Life Sciences*. Cambridge University Press.
- Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression* (3rd ed.). SAGE.
- Holling, C. S. (1959). Some characteristics of simple types of predation and parasitism. *The Canadian Entomologist*, **91**(7), 385–398.
- Ives, A. R. (2015). For testing the significance of regression coefficients, go ahead and log-transform count data. *Methods in Ecology and Evolution*, **6**(7), 828–835.
- Ives, A. R., Cardinale, B. J., & Snyder, W. E. (2005). A synthesis of subdisciplines: predator–prey interactions, and biodiversity and ecosystem functioning. *Ecology Letters*, **8**(1), 102–116.
- Bruno, J. F., & Cardinale, B. J. (2008). Cascading effects of predator richness. *Frontiers in Ecology and the Environment*, **6**(10), 539–546.
- Langsrud, Ø. (2003). ANOVA for unbalanced data: use Type II instead of Type III sums of squares. *Statistics and Computing*, **13**(2), 163–167.
- Levene, H. (1960). Robust tests for equality of variances. In Olkin, I. (Ed.), *Contributions to Probability and Statistics*. Stanford University Press.
- Quinn, G. P., & Keough, M. J. (2002). *Experimental Design and Data Analysis for Biologists*. Cambridge University Press.

---

## Figure Index

| Figure | File | Content |
|---|---|---|
| Fig 1 | `fig1_density_distribution.png` | Histogram + density curve of raw Density values |
| Fig 2 | `fig2_boxplots_by_factor.png` | Box plots by Loach and Bullhead presence separately |
| Fig 3 | `fig3_violin_treatment.png` | Violin + jitter plots by 2×2 treatment combination |
| Fig 4 | `fig4_interaction_plot.png` | EDA interaction plot (raw means ± 95% CI) |
| Fig 5a | `fig5a_diagnostics_original.png` | Standard 4-panel diagnostic plots – original-scale model |
| Fig 5b | `fig5b_diagnostics_log.png` | Standard 4-panel diagnostic plots – log-scale model |
| Fig 5c | `fig5c_cooks_distance.png` | Cook's distance bar chart (log model) |
| Fig 6 | `fig6_final_interaction_emmeans.png` | Final emmeans interaction plot ± 95% CI (back-transformed) |
| Fig 7 | `fig7_trajectories.png` | Mechanistic model population trajectories (all treatments) |
| Fig 8 | `fig8_oat_sensitivity.png` | OAT sensitivity spider chart |
| Fig 8b | `fig8b_tornado_chart.png` | OAT tornado chart (ranked sensitivity indices) |
| Fig 9 | `fig9_monte_carlo.png` | Monte Carlo equilibrium density distributions (faceted) |
| Fig 10 | `fig10_mc_uncertainty.png` | Monte Carlo median ± 95% uncertainty interval by treatment |
