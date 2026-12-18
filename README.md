# Neoadjuvant Breast Cancer Therapy: Treatment Response, Early MRI and Survival

**A biostatistics portfolio project using public data from the I-SPY 2 and I-SPY 1 trials**

In neoadjuvant therapy, breast cancer is treated with systemic therapy *before* surgery. The tumor's response can then be measured directly, as **pathologic complete response (pCR)**, meaning no invasive cancer left in the breast or lymph nodes at surgery. This project analyses two public trial datasets to answer three connected questions:

1. **Which treatments raise pCR, and for whom?** (I-SPY2, n = 985, 13 treatment arms)
2. **Can MRI during treatment tell us early who will reach pCR?** (I-SPY1, n = 221, four MRI timepoints)
3. **Does pCR translate into longer recurrence-free survival?** (I-SPY1, median follow-up 3.8 years)

The analyses are implemented in **Python** and, in parallel, in **SAS** (`PROC LOGISTIC`, `PROC MIXED`, `PROC LIFETEST`, `PROC PHREG`, `PROC MULTTEST`; see [`sas/`](sas/README.md)). The SAS part also includes a clinical-trial style package: ADaM-style datasets, macro-driven TLFs and independent QC by double programming.

The emphasis is on **getting the statistics right**: subtype-specific comparisons instead of pooled rankings, multiplicity control, Bayesian probabilities alongside p-values, internal validation and calibration of prediction models, decision-curve analysis, and a landmark design that avoids immortal-time bias.

---

## Key findings at a glance

| | Finding |
|---|---|
| **Biology dominates** | pCR ranged from **11%** (HR+/HER2−, MammaPrint High1) to **67%** (HR−/HER2+, High2) before any treatment effect. MammaPrint High2 nearly tripled the odds of pCR beyond HR/HER2 (OR 2.66, 95% CI 1.87–3.79). |
| **Treatment effects are subtype-specific** | In triple-negative disease, adding **pembrolizumab** (66% vs 20%) or **veliparib + carboplatin** (55% vs 20%) to paclitaxel produced the largest gains. These were the only 2 of 24 comparisons to survive Holm correction. |
| **Naive rankings mislead** | Ranking arms by raw pCR within HR status puts three HER2-targeted arms on top among HR− patients, because they enrolled only HER2+ patients. |
| **Mid-treatment MRI predicts pCR** | Each 10% less shrinkage at the inter-regimen MRI lowered the odds of pCR (OR 0.81, 0.71–0.92). Optimism-corrected AUC rose from 0.74 (clinical) to 0.78, and the model stayed well calibrated. |
| **Pre-surgery MRI cannot replace pathology** | "No visible tumor" on the final MRI detected only **50%** of pCRs. Among patients with no visible tumor, 41% still had residual cancer. |
| **pCR → better survival** | 5-year RFS was 85% with pCR vs 67% without. Adjusted HR 0.30 (0.14–0.66). Patients with RCB III had a 5-year RFS of 46%. |
| **Confounding matters** | The unadjusted log-rank p was only 0.043. Adjusting for subtype gave p = 0.003, because pCR is most common in the subtypes with the worst baseline prognosis. |

---

## Data

| Dataset | Source | Patients | Content |
|---|---|---|---|
| **I-SPY2** Imaging Cohort 1, clinical data | [TCIA: I-SPY2 collection](https://wiki.cancerimagingarchive.net/x/OKAvB) | 985 | Treatment arm, HR, HER2, MammaPrint, pCR, age, race, menopausal status |
| **I-SPY1** (ACRIN 6657), clinical and outcome subset | [TCIA: I-SPY1 collection](https://wiki.cancerimagingarchive.net/display/Public/I-SPY1) | 221 | Subtype, MRI tumor longest diameter at 4 timepoints, pCR, residual cancer burden (RCB), recurrence-free and overall survival |

The data files are not stored in this repository. See [`data/README.md`](data/README.md) for download instructions and citation requirements.

---

## Part A. I-SPY2: Which treatments raise pCR, and for whom?

**Notebook:** [`notebooks/01_ispy2_treatment_response.ipynb`](notebooks/01_ispy2_treatment_response.ipynb)

### Design decisions

- **Compare within subtype, against the matching control.** HER2-targeted drugs were given only to HER2+ patients, so every arm is compared with its own subtype's control: paclitaxel for HER2−, paclitaxel + trastuzumab for HER2+.
- **Report uncertainty, not rankings.** Each comparison gets a risk difference with a Newcombe 95% CI, a Fisher exact test, Holm and Benjamini–Hochberg adjustment across all 24 comparisons, and a **Bayesian posterior probability that the arm beats control** (Beta(1,1) priors). The Bayesian quantity mirrors how I-SPY2 itself made decisions.
- **Adjusted models.** Within each HER2 stratum, a logistic regression `pCR ~ arm + HR + MammaPrint` estimates odds ratios, and a likelihood-ratio test checks for arm × HR interaction.
- **Data cleaning.** Free-text menopausal status (7 spellings of 5 categories) and race (10 spellings) were harmonised before analysis.

### Tumor biology sets the baseline

![pCR by subtype and MammaPrint](results/figures/A1_pcr_by_subtype_mammaprint.png)

pCR rates differ about six-fold across subtype × MammaPrint groups. HR status, HER2 status and MammaPrint class are each strongly associated with pCR. MammaPrint adds independent information (likelihood-ratio p < 0.001). Age, race and menopausal status were not associated with pCR (Table 1).

### Treatment effects by subtype

![Forest plot of arm vs control](results/figures/A2_forest_arm_vs_control.png)

| Subtype | Arm | pCR arm vs control | Difference (95% CI) | P(arm > control) | Holm p |
|---|---|---|---|---|---|
| HR−/HER2− | Paclitaxel + Pembrolizumab | 66% vs 20% | +45 pp (+24, +61) | >0.999 | <0.001 |
| HR−/HER2− | Paclitaxel + Veliparib (ABT 888) + Carboplatin | 55% vs 20% | +35 pp (+16, +51) | >0.999 | 0.006 |
| HR+/HER2+ | T-DM1 + Pertuzumab | 51% vs 16% | +36 pp (+9, +54) | 0.995 | 0.36 |
| HR+/HER2+ | Paclitaxel + Pertuzumab + Trastuzumab | 48% vs 16% | +33 pp (+5, +53) | 0.989 | 0.59 |
| HR−/HER2+ | Paclitaxel + Pertuzumab + Trastuzumab | 80% vs 42% | +38 pp (+2, +64) | 0.977 | 0.88 |
| HR+/HER2− | Paclitaxel + Pembrolizumab | 30% vs 15% | +15 pp (+1, +32) | 0.979 | 0.88 |

*Full results for all 24 comparisons: [`results/tables/A_arm_vs_control_full.csv`](results/tables/A_arm_vs_control_full.csv).*

**How to read the gap between the two right-hand columns.** Several arms have a posterior probability above 0.97 of beating control, yet a Holm-adjusted p-value far above 0.05. The two numbers answer different questions. Holm protects against *any* false positive across 24 tests in cells of 12–60 patients. The posterior probability describes the evidence for *one* arm in *one* subtype. That tension is exactly why I-SPY2 used Bayesian adaptive methods instead of per-cell hypothesis tests.

**Interaction.** Arm effects did not differ significantly between HR+ and HR− patients within either HER2 stratum (p = 0.48 and 0.94). With these sample sizes the test has low power, so subtype-specific estimates are still reported.

### Consistency with the published trial results

This simplified analysis agrees qualitatively with the arms that formally "graduated" in I-SPY2:

- Veliparib + carboplatin in triple-negative disease ([Rugo et al., NEJM 2016](https://pmc.ncbi.nlm.nih.gov/articles/5259561))
- Pembrolizumab across HER2− signatures ([Nanda et al., JAMA Oncol 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7058271))
- T-DM1 + pertuzumab and paclitaxel + trastuzumab + pertuzumab across HER2+ subtypes ([Clark et al., Nat Commun 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8571284))

One instructive difference is **neratinib in HR−/HER2+**, which graduated in the trial ([Park et al., NEJM 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5259558)) but shows only P(arm > control) = 0.75 here. The trial compared neratinib with *concurrently randomised* controls and used a longitudinal model that borrowed information from MRI. This analysis has only 12 control patients in that subtype, and enrollment dates are not available to restrict to concurrent controls.

---

## Part B. I-SPY1: Early MRI response, pCR and survival

**Notebook:** [`notebooks/02_ispy1_mri_response_survival.ipynb`](notebooks/02_ispy1_mri_response_survival.ipynb)

### How tumors shrink during treatment

![MRI trajectories](results/figures/B1_mri_trajectories.png)

Tumors that went on to pCR shrank faster at every timepoint. Median change was −15% vs −6% at the early scan, −47% vs −26% after the first regimen, and −98% vs −50% before surgery.

A **linear mixed model** on log tumor size (random intercept per patient, all available measurements) confirmed that the trajectories diverge clearly from the inter-regimen scan onwards. Relative to baseline, tumor size at that scan was 41% smaller in the pCR group than in the non-pCR group (ratio 0.59, 95% CI 0.42–0.82). At the early scan (ratio 0.90, p = 0.51) the difference was not yet clear.

### Predicting pCR from mid-treatment MRI

Three nested logistic models were pre-specified, each with at most 4 degrees of freedom (186 patients, 48 pCR events):

| Model | Predictors | Optimism-corrected AUC | Brier | Calibration slope |
|---|---|---|---|---|
| M0 Clinical | subtype + baseline tumor size | 0.74 | 0.169 | 0.93 |
| M1 + Early MRI | M0 + % change at early scan | 0.76 | 0.161 | 0.91 |
| M2 + Inter-regimen MRI | M0 + % change after first regimen | **0.78** | **0.155** | 0.92 |

- Adding inter-regimen shrinkage improved fit: likelihood-ratio p < 0.001. The odds ratio was 0.81 per 10 percentage points *less* shrinkage, and the AUC gain was +0.044 (bootstrap 95% CI +0.005 to +0.099).
- The DeLong test on the same AUC difference (SAS `ROCCONTRAST`) gave p = 0.10. For nested models the likelihood-ratio test is the appropriate and more powerful test of added value; DeLong comparisons of nested models are known to be conservative. Taken together, mid-treatment MRI clearly carries independent information, but the gain in discrimination is modest.
- A restricted cubic spline showed no evidence of non-linearity (p = 0.61).
- Performance was corrected for optimism with **500 bootstrap refits**. Curves use out-of-sample predictions from 20 × repeated 5-fold cross-validation.

![ROC and calibration](results/figures/B2_pcr_model_roc_calibration.png)

![Decision curve](results/figures/B3_pcr_decision_curve.png)

The decision curve asks whether using the model to guide a decision would do more good than harm. Above a risk threshold of about 20%, the MRI model gives higher net benefit than the clinical model and than treating everyone the same.

### Can pre-surgery MRI replace pathology?

| | pCR | No pCR |
|---|---|---|
| **MRI: no visible tumor** | 27 | 19 |
| **MRI: residual tumor** | 27 | 131 |

Sensitivity is 50% (95% CI 37–63%), specificity 87% (81–92%) and PPV 59% (44–72%). The final MRI misses half of all pCRs, and 41% of radiologic complete responses still had residual cancer at surgery. **MRI alone cannot safely identify patients who could skip surgery.**

### pCR, residual cancer burden and recurrence-free survival

pCR is known only after surgery. Comparing survival from the start of chemotherapy would give pCR patients credit for months in which they could not yet have been classified (**immortal-time bias**). The analysis therefore starts at a **6-month landmark** (3 patients with an earlier event or censoring were excluded; n = 207, 54 events).

![Kaplan-Meier RFS](results/figures/B4_km_rfs_pcr_rcb.png)

| Analysis | Result |
|---|---|
| 5-year RFS | pCR 85% vs no pCR 67% |
| Unadjusted log-rank | p = 0.043 |
| Cox, adjusted for age, stratified by subtype | **HR 0.30 (95% CI 0.14–0.66), p = 0.003** |
| RCB class | 5-year RFS 85% (RCB 0), 87% (I), 76% (II), **46% (III)**; log-rank p < 0.001 |
| MRI response beyond pCR | HR 1.12 per +10% less shrinkage (1.03–1.21), p = 0.008; C-index 0.675 → 0.700 |

**Why adjustment strengthens the association.** pCR is most common in HER2+ and triple-negative disease, and those subtypes have the highest baseline recurrence risk. The unadjusted comparison mixes the protective effect of pCR with the poor prognosis of these subtypes. Once subtype is accounted for, the association becomes clearly visible.

**Model checks.** Schoenfeld residuals flagged non-proportional hazards for triple-negative vs HR+/HER2− (p = 0.022), which reflects the early-recurrence pattern of triple-negative disease. Subtype was therefore handled by **stratification** (a separate baseline hazard per subtype), after which no violation remained for pCR.

**By subtype (descriptive).** The pCR hazard ratio was 0.19 (0.04–0.86) in triple-negative and 0.49 (0.19–1.26) in HER2+ disease. In HR+/HER2− the ordinary hazard ratio was not estimable, because none of the 8 patients with pCR had an event. Firth's penalised likelihood (SAS) gives HR 0.29 with a profile-likelihood CI of 0.002–2.1, which is uninformative. The interaction test was not significant (p = 0.33), although it had very low power.

---

## Statistical methods used

| Area | Methods |
|---|---|
| Data quality | Harmonisation of free-text categories, consistency checks (pCR vs RCB, RFS vs OS clocks), missing-data assessment |
| Group comparisons | Wilson and Newcombe confidence intervals, Fisher exact, chi-square, Mann–Whitney U |
| Multiplicity | Holm (family-wise error), Benjamini–Hochberg (false discovery rate) |
| Bayesian | Beta-binomial posterior probability of superiority, credible intervals |
| Regression | Logistic regression, likelihood-ratio tests, interaction tests, restricted cubic splines |
| Longitudinal | Linear mixed-effects model with random intercepts |
| Prediction | Bootstrap optimism correction (Harrell), repeated cross-validation, AUC, Brier score, calibration slope and plot, decision-curve analysis |
| Diagnostic accuracy | Sensitivity, specificity, PPV, NPV with Wilson CIs |
| Survival | Landmark analysis, Kaplan–Meier, log-rank, Cox regression (stratified), Schoenfeld residual tests, C-index |

## Limitations

- **Observational comparisons within an adaptive trial.** I-SPY2 allocation probabilities changed over time and enrollment dates are unavailable, so controls are not restricted to concurrent patients. Part A estimates are exploratory.
- **Small cells.** Many arm × subtype groups have fewer than 30 patients, and some controls have 12–19.
- **Simplified Bayesian model.** Independent priors with no borrowing across subtypes and no longitudinal MRI component, unlike the trial's own model.
- **Complete-case analysis in Part B.** 26 patients lacked one of the first three MRI measurements. Their pCR rate (35%) did not differ significantly from the rest (26%, p = 0.35), but bias cannot be ruled out. Multiple imputation would be a natural extension.
- **One-dimensional MRI measurement.** Longest diameter is cruder than the functional tumor volume used in I-SPY2.
- **Internal validation only.** No external cohort with the same MRI timepoints was available.
- **Surrogate endpoint.** pCR is a surrogate. The survival analysis is based on 54 events.

---

## Repository structure

```
├── README.md                      ← this report
├── requirements.txt
├── data/
│   └── README.md                  ← where to download the data (data files are not committed)
├── analysis/                      ← plain Python scripts with # %% cells (run in VS Code)
│   ├── 01_ispy2_treatment_response.py
│   └── 02_ispy1_mri_response_survival.py
├── notebooks/                     ← the same analyses as executed Jupyter notebooks
│   ├── 01_ispy2_treatment_response.ipynb
│   └── 02_ispy1_mri_response_survival.ipynb
├── sas/                           ← SAS 9.4 implementation (SAS OnDemand for Academics)
│   ├── 00_setup_import.sas
│   ├── 01_ispy2_treatment_response.sas
│   ├── 02_ispy1_mri_response_survival.sas
│   ├── 11_adam_ispy1.sas          ← ADaM-style ADSL and ADTTE
│   ├── 12_tlf_ispy1.sas           ← macro-driven tables, figure and listing (RTF/PDF)
│   └── 13_qc_double_programming.sas  ← independent QC with PROC COMPARE
└── results/
    ├── figures/                   ← all figures used in this report
    └── tables/                    ← all result tables (CSV)
```

## How to run

```bash
git clone <this-repo-url>
cd <repo>
python -m pip install -r requirements.txt
# download the two Excel files into data/ (see data/README.md)
python analysis/01_ispy2_treatment_response.py
python analysis/02_ispy1_mri_response_survival.py
```

For the SAS version, see [`sas/README.md`](sas/README.md).

**Cross-validation of the two implementations.** The SAS programs reproduce the Python results: identical odds ratios, risk differences, Newcombe intervals, Holm/BH-adjusted p-values, Kaplan–Meier estimates and Cox hazard ratios. Bayesian probabilities agree within Monte Carlo error (±0.003).

Each script finds the `data/` folder itself and writes figures and tables to `results/`. In VS Code, the `# %%` markers allow running cell by cell in the Interactive Window. The notebooks in `notebooks/` contain the same code with saved outputs.

Tested with Python 3.13, pandas 2.3, statsmodels 0.15, scikit-learn 1.9 and lifelines 0.30. The full run takes about one minute.

## References

- Rugo HS et al. Adaptive randomization of veliparib–carboplatin treatment in breast cancer. *N Engl J Med* 2016;375:23–34.
- Park JW et al. Adaptive randomization of neratinib in early breast cancer. *N Engl J Med* 2016;375:11–22.
- Nanda R et al. Effect of pembrolizumab plus neoadjuvant chemotherapy on pathologic complete response in women with early-stage breast cancer: an analysis of the ongoing phase 2 adaptively randomized I-SPY2 trial. *JAMA Oncol* 2020;6:676–684.
- Clark AS et al. Neoadjuvant T-DM1/pertuzumab and paclitaxel/trastuzumab/pertuzumab for HER2+ breast cancer in the adaptively randomized I-SPY2 trial. *Nat Commun* 2021;12:6428.
- Harrell FE. *Regression Modeling Strategies*, 2nd ed. Springer, 2015.
- Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making* 2006;26:565–574.

## Author

**Olgica Zaric**
Biostatistics and data analytics portfolio: Python, SAS, statistical modelling, clinical trial data.
