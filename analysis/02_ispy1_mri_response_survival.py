# %% [markdown]
# # Part B. I-SPY1: Early MRI Response, pCR and Survival
#
# **Data:** I-SPY 1 TRIAL (ACRIN 6657 / CALGB 150007), TCIA shared clinical and outcome subset.
# 221 women with locally advanced breast cancer, neoadjuvant anthracycline (AC) followed by a taxane.
# Tumor longest diameter (LD) was measured on MRI at four timepoints:
#
# | Timepoint | Label | Timing |
# |---|---|---|
# | T1 | Baseline | before treatment |
# | T2 | Early | 1–3 days after the start of cycle 2 of AC |
# | T3 | Inter-regimen | after AC, before the taxane |
# | T4 | Pre-surgery | after all chemotherapy |
#
# **Questions**
#
# 1. **Prediction.** Does early MRI shrinkage predict pathologic complete response (pCR) beyond receptor subtype and baseline tumor size?
# 2. **Diagnosis.** Can the pre-surgery MRI identify pCR well enough to stand in for surgical pathology?
# 3. **Prognosis.** Is pCR (and residual cancer burden) associated with recurrence-free survival (RFS), and does MRI response add prognostic information beyond pCR?
#
# **Pre-specified choices** (fixed before modelling, to limit overfitting with about 50 pCR events):
#
# - pCR models use at most 5 degrees of freedom: subtype (2), baseline LD (1), percentage change in LD (1–2).
# - Model performance is reported with **bootstrap optimism correction** (Harrell, 500 resamples). Apparent performance on the training data is optimistic.
# - Survival analyses that use pCR start at a **6-month landmark**. pCR is only known after surgery, so counting time before surgery would create immortal-time bias.

# %%
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.proportion import proportion_confint
from scipy import stats
from sklearn.metrics import roc_auc_score, roc_curve, brier_score_loss
from sklearn.model_selection import StratifiedKFold
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test, proportional_hazard_test

try:
    from IPython.display import display
except ImportError:
    display = print

warnings.filterwarnings("ignore", category=FutureWarning)


def find_root():
    start = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
    for p in [start, *start.parents]:
        if (p / "data").is_dir():
            return p
    raise FileNotFoundError("Could not find the project's 'data' folder.")


ROOT = find_root()
DATA = ROOT / "data"
FIG = ROOT / "results" / "figures"
TAB = ROOT / "results" / "tables"
FIG.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(2026)

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
RAMP = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]          # ordinal: RCB 0 → III
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 110, "legend.frameon": False})
pd.set_option("display.width", 160)
pd.set_option("display.max_columns", 30)


def savefig(fig, name):
    fig.savefig(FIG / name, dpi=200, bbox_inches="tight")
    plt.show()


def fmt_p(p):
    return "<0.001" if p < 0.001 else f"{p:.3f}"

# %% [markdown]
# ## B1. Data loading, quality checks and derived variables

# %%
xlsx = sorted(DATA.glob("*SPY-1*.xlsx")) + sorted(DATA.glob("*SPY1*.xlsx"))
if not xlsx:
    raise FileNotFoundError(f"Put the I-SPY1 clinical/outcome workbook (.xlsx) in {DATA}")
clin = pd.read_excel(xlsx[0], sheet_name="TCIA Patient Clinical Subset")
outc = pd.read_excel(xlsx[0], sheet_name="TCIA Outcomes Subset")
clin = clin[clin.SUBJECTID.notna()]
outc = outc[outc.SUBJECTID.notna()]
print("Clinical rows:", len(clin), "| outcome rows:", len(outc))

d = clin.drop(columns="DataExtractDt").merge(outc.drop(columns="DataExtractDt"), on="SUBJECTID", how="inner")
d = d.rename(columns={"MRI LD Baseline": "LD1", "MRI LD 1-3dAC": "LD2", "MRI LD InterReg": "LD3",
                      "MRI LD PreSurg": "LD4", "survDtD2 (tx)": "OS_days", "PCR": "pCR",
                      "HR_HER2_STATUS": "subtype_raw"})
d["subtype"] = d.subtype_raw.map({"HRposHER2neg": "HR+/HER2−", "HER2pos": "HER2+", "TripleNeg": "Triple negative"})
SUBTYPES = ["HR+/HER2−", "HER2+", "Triple negative"]
d["dead"] = (d.sstat == 8).astype(int)
d["RCB"] = d.RCBClass.map({0: "RCB 0 (pCR)", 1: "RCB I", 2: "RCB II", 3: "RCB III"})
for t in (2, 3, 4):
    d[f"chg{t}"] = (d[f"LD{t}"] - d.LD1) / d.LD1 * 100          # % change from baseline (negative = shrinkage)
print("Merged cohort:", len(d))

checks = pd.Series({
    "Duplicate IDs": d.SUBJECTID.duplicated().sum(),
    "Missing subtype": d.subtype.isna().sum(),
    "Missing pCR (no surgery)": d.pCR.isna().sum(),
    "RCB = 0 but pCR = 0 (inconsistent)": ((d.RCBClass == 0) & (d.pCR == 0)).sum(),
    "pCR = 1 but RCB > 0 (inconsistent)": ((d.RCBClass > 0) & (d.pCR == 1)).sum(),
    "RFS time > overall-survival time": (d.RFS > d.OS_days).sum(),
    "Race code 0 (not in dictionary)": (d.race_id == 0).sum(),
})
display(checks.to_frame("n"))

# %% [markdown]
# RFS is measured from the start of chemotherapy and overall survival from study entry, so the two clocks have different origins. A small excess of RFS over OS time is therefore plausible and does not by itself indicate an error. It is reported rather than "fixed". Race code 0 is not defined in the data dictionary and is treated as missing.

# %%
d.loc[d.race_id == 0, "race_id"] = np.nan
miss = d[["age", "subtype", "LD1", "LD2", "LD3", "LD4", "pCR", "RCBClass", "RFS"]].isna().sum()
miss = pd.DataFrame({"missing": miss, "pct": (miss / len(d) * 100).round(1)})
miss.to_csv(TAB / "B_missingness.csv")
miss

# %% [markdown]
# ### Is MRI missingness related to outcome?
#
# If patients with missing MRI measurements differ in pCR rate, a complete-case analysis could be biased.

# %%
d["any_mri_missing"] = d[["LD1", "LD2", "LD3"]].isna().any(axis=1)
ct = pd.crosstab(d.any_mri_missing, d.pCR)
print(ct)
print(f"pCR rate, complete MRI: {d.loc[~d.any_mri_missing, 'pCR'].mean():.2f} | "
      f"missing T1–T3: {d.loc[d.any_mri_missing, 'pCR'].mean():.2f} | Fisher p = {fmt_p(stats.fisher_exact(ct)[1])}")

# %% [markdown]
# ## B2. Cohort description (Table 1, by pCR)

# %%
def table1(df):
    g0, g1 = df[df.pCR == 0], df[df.pCR == 1]
    q = lambda x: f"{x.median():.0f} ({x.quantile(.25):.0f}–{x.quantile(.75):.0f})"
    rows = [("N", f"{len(df)}", f"{len(g0)}", f"{len(g1)}", "")]
    for v, lab in [("age", "Age, years"), ("LD1", "Baseline MRI LD, mm"),
                   ("chg2", "Early LD change, %"), ("chg3", "Inter-regimen LD change, %")]:
        a, b = g0[v].dropna(), g1[v].dropna()
        rows.append((f"{lab}, median (IQR)", q(df[v].dropna()), q(a), q(b), fmt_p(stats.mannwhitneyu(a, b).pvalue)))
    ct = pd.crosstab(df.subtype, df.pCR).loc[SUBTYPES]
    rows.append(("Subtype, n (%)", "", "", "", fmt_p(stats.chi2_contingency(ct)[1])))
    for s in SUBTYPES:
        n = ct.loc[s].sum()
        rows.append((f"   {s}", f"{n} ({n/len(df)*100:.0f}%)", f"{ct.loc[s,0]} ({ct.loc[s,0]/len(g0)*100:.0f}%)",
                     f"{ct.loc[s,1]} ({ct.loc[s,1]/len(g1)*100:.0f}%)", ""))
    return pd.DataFrame(rows, columns=["Characteristic", "Overall", "No pCR", "pCR", "p"]).set_index("Characteristic")

t1 = table1(d[d.pCR.notna() & d.subtype.notna()])
t1.to_csv(TAB / "B_table1_by_pcr.csv")
t1

# %% [markdown]
# ## B3. How tumors shrink: longitudinal MRI trajectories
#
# The figure shows median percentage change in LD from baseline (with interquartile range) at each timepoint, split by the eventual pathologic outcome. A linear mixed model on log tumor size, with a random intercept per patient, tests whether the trajectories diverge:
#
# `log(LD + 1) ~ timepoint × pCR + subtype + (1 | patient)`
#
# The mixed model uses every available measurement, so a patient with a missing timepoint still contributes the others.

# %%
TP = {"LD1": "Baseline", "LD2": "Early", "LD3": "Inter-regimen", "LD4": "Pre-surgery"}
base = d[d.pCR.notna() & d.subtype.notna() & d.LD1.notna()].assign(LD_base=lambda x: x.LD1)
long = (base.melt(id_vars=["SUBJECTID", "pCR", "subtype", "LD_base"], value_vars=list(TP),
                  var_name="tp", value_name="LD").dropna(subset=["LD"]).reset_index(drop=True))
long["pct"] = (long.LD - long.LD_base) / long.LD_base * 100
long["time"] = long.tp.map({k: i for i, k in enumerate(TP)})

summ = long.groupby(["pCR", "time"]).pct.agg(med="median", q1=lambda x: x.quantile(.25),
                                             q3=lambda x: x.quantile(.75), n="size").reset_index()
fig, ax = plt.subplots(figsize=(7.5, 4.3))
for k, col, lab in [(0, BLUE, "No pCR"), (1, ORANGE, "pCR")]:
    s = summ[summ.pCR == k]
    ax.fill_between(s.time, s.q1, s.q3, color=col, alpha=0.15, lw=0)
    ax.plot(s.time, s.med, color=col, lw=2, marker="o", ms=7, mec="white", mew=1.5, label=lab)
    ax.text(3.08, s.med.iloc[-1], f"{lab}  {s.med.iloc[-1]:.0f}%", va="center", color=INK, fontsize=9)
ax.axhline(0, color=MUTED, lw=1)
ax.set_xticks(range(4), list(TP.values()))
ax.set_xlim(-0.2, 3.7)
ax.set_ylabel("Change in MRI longest diameter from baseline (%)")
ax.yaxis.grid(True, color=GRID)
ax.legend(loc="lower left")
ax.set_title("Tumors that reach pCR shrink faster from the first weeks of treatment\nMedian and IQR",
             loc="left", fontsize=11, color=INK)
savefig(fig, "B1_mri_trajectories.png")

long["logLD"] = np.log1p(long.LD)
long["tp_cat"] = pd.Categorical(long.tp.map(TP), categories=list(TP.values()))
mm = smf.mixedlm("logLD ~ C(tp_cat) * pCR + C(subtype)", long, groups=long.SUBJECTID).fit(reml=True)
inter_terms = [t for t in mm.params.index if ":pCR" in t]
mm_tab = pd.DataFrame({"ratio_vs_noPCR": np.exp(mm.params[inter_terms]),
                       "lo": np.exp(mm.conf_int().loc[inter_terms, 0]),
                       "hi": np.exp(mm.conf_int().loc[inter_terms, 1]),
                       "p": mm.pvalues[inter_terms]}).round(3)
mm_tab.index = [t.split("T.")[1].split("]")[0] for t in inter_terms]
print("Mixed model: ratio of (LD+1) at each timepoint relative to baseline, pCR vs no pCR")
mm_tab.to_csv(TAB / "B_mixed_model_interaction.csv")
mm_tab

# %% [markdown]
# ## B4. Does early MRI response predict pCR?
#
# Three nested logistic models are fitted on the same complete-case sample (patients with subtype, pCR and LD at T1–T3):
#
# | Model | Predictors | df |
# |---|---|---|
# | M0 Clinical | subtype + baseline LD | 3 |
# | M1 + Early | M0 + % change at T2 | 4 |
# | M2 + Inter-regimen | M0 + % change at T3 | 4 |
#
# Evaluation:
#
# - **Likelihood-ratio test** of each MRI model against M0
# - **AUC** (discrimination), **Brier score** and **calibration slope**, each corrected for optimism by bootstrap
# - **Decision curve analysis**: net benefit across clinically plausible risk thresholds
# - Linearity of the change term is checked with a restricted cubic spline (LR test)

# %%
cc = d.dropna(subset=["subtype", "pCR", "LD1", "LD2", "LD3"]).copy()
cc["pCR"] = cc.pCR.astype(int)
cc["LD1_cm"] = cc.LD1 / 10
cc["chg2_10"] = cc.chg2 / 10          # per 10 percentage points
cc["chg3_10"] = cc.chg3 / 10
print(f"Complete-case sample: n = {len(cc)}, pCR events = {cc.pCR.sum()}")

FORMULAS = {
    "M0 Clinical": "pCR ~ C(subtype, Treatment('HR+/HER2−')) + LD1_cm",
    "M1 + Early change": "pCR ~ C(subtype, Treatment('HR+/HER2−')) + LD1_cm + chg2_10",
    "M2 + Inter-regimen change": "pCR ~ C(subtype, Treatment('HR+/HER2−')) + LD1_cm + chg3_10",
}
fits = {k: smf.logit(f, cc).fit(disp=0) for k, f in FORMULAS.items()}

or_rows = []
for k, m in fits.items():
    ci = m.conf_int()
    for t in m.params.index[1:]:
        lab = (t.replace("C(subtype, Treatment('HR+/HER2−'))[T.", "Subtype: ").replace("]", "")
                .replace("LD1_cm", "Baseline LD (per cm)").replace("chg2_10", "Early LD change (per +10%)")
                .replace("chg3_10", "Inter-regimen LD change (per +10%)"))
        or_rows.append(dict(model=k, term=lab, OR=np.exp(m.params[t]), lo=np.exp(ci.loc[t, 0]),
                            hi=np.exp(ci.loc[t, 1]), p=m.pvalues[t]))
ors = pd.DataFrame(or_rows)
ors.round(3).to_csv(TAB / "B_pcr_model_odds_ratios.csv", index=False)
display(ors.round(3))

for k in ["M1 + Early change", "M2 + Inter-regimen change"]:
    lr = 2 * (fits[k].llf - fits["M0 Clinical"].llf)
    print(f"LR test {k} vs M0: chi2 = {lr:.2f}, df = 1, p = {fmt_p(stats.chi2.sf(lr, 1))}")

# Linearity check for the inter-regimen change
m_spl = smf.logit("pCR ~ C(subtype, Treatment('HR+/HER2−')) + LD1_cm + cr(chg3, df=3)", cc).fit(disp=0)
lr_lin = 2 * (m_spl.llf - fits["M2 + Inter-regimen change"].llf)
print(f"Non-linearity of inter-regimen change (spline vs linear): p = {fmt_p(stats.chi2.sf(lr_lin, m_spl.df_model - fits['M2 + Inter-regimen change'].df_model))}")

# %% [markdown]
# ### Internal validation: bootstrap optimism correction
#
# For each of 500 bootstrap samples, the model is refitted and evaluated both on the bootstrap sample and on the original data. The average difference (the optimism) is subtracted from the apparent performance. This estimates how the model would perform on new patients from the same population.

# %%
def perf(y, p, lp=None, y_for_slope=None):
    out = {"AUC": roc_auc_score(y, p), "Brier": brier_score_loss(y, p)}
    if lp is not None:
        slope = sm.Logit(y_for_slope, sm.add_constant(lp)).fit(disp=0).params.iloc[1]
        out["Cal. slope"] = slope
    return out


def bootstrap_validate(formula, data, B=500):
    m = smf.logit(formula, data).fit(disp=0)
    app = perf(data.pCR, m.predict(data), m.predict(data, which="linear"), data.pCR)
    opt = {k: [] for k in app}
    n = len(data)
    for _ in range(B):
        bs = data.iloc[RNG.integers(0, n, n)]
        if bs.pCR.nunique() < 2:
            continue
        try:
            mb = smf.logit(formula, bs).fit(disp=0, warn_convergence=False)
        except Exception:
            continue
        pb_boot = perf(bs.pCR, mb.predict(bs), mb.predict(bs, which="linear"), bs.pCR)
        pb_orig = perf(data.pCR, mb.predict(data), mb.predict(data, which="linear"), data.pCR)
        for k in app:
            opt[k].append(pb_boot[k] - pb_orig[k])
    return {k: (app[k], app[k] - np.mean(opt[k])) for k in app}


val_rows = []
for k, f in FORMULAS.items():
    res = bootstrap_validate(f, cc)
    val_rows.append({"model": k, **{f"{m} apparent": v[0] for m, v in res.items()},
                     **{f"{m} corrected": v[1] for m, v in res.items()}})
val = pd.DataFrame(val_rows).set_index("model").round(3)
val.to_csv(TAB / "B_pcr_model_validation.csv")
val

# %%
# Bootstrap CI for the gain in AUC (M2 vs M0), refitting both models in each resample
dauc = []
for _ in range(1000):
    bs = cc.iloc[RNG.integers(0, len(cc), len(cc))]
    try:
        a0 = roc_auc_score(bs.pCR, smf.logit(FORMULAS["M0 Clinical"], bs).fit(disp=0).predict(bs))
        a2 = roc_auc_score(bs.pCR, smf.logit(FORMULAS["M2 + Inter-regimen change"], bs).fit(disp=0).predict(bs))
        dauc.append(a2 - a0)
    except Exception:
        pass
dauc = np.array(dauc)
print(f"ΔAUC (M2 − M0) = {np.median(dauc):.3f}, 95% bootstrap CI {np.quantile(dauc,.025):.3f} to {np.quantile(dauc,.975):.3f}")

# %% [markdown]
# ### ROC, calibration and decision curves
#
# The curves use **out-of-sample predictions** from 5-fold cross-validation repeated 20 times (averaged per patient), so they show realistic rather than apparent performance.

# %%
def cv_predictions(formula, data, reps=20, k=5):
    preds = np.zeros((reps, len(data)))
    for r in range(reps):
        skf = StratifiedKFold(k, shuffle=True, random_state=r)
        for tr, te in skf.split(data, data.pCR):
            m = smf.logit(formula, data.iloc[tr]).fit(disp=0)
            preds[r, te] = m.predict(data.iloc[te])
    return preds.mean(axis=0)


cvp = {k: cv_predictions(f, cc) for k, f in FORMULAS.items()}
COLS = {"M0 Clinical": BLUE, "M1 + Early change": AQUA, "M2 + Inter-regimen change": ORANGE}

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
ax = axes[0]
for k, p in cvp.items():
    fpr, tpr, _ = roc_curve(cc.pCR, p)
    ax.plot(fpr, tpr, color=COLS[k], lw=2, label=f"{k}  (CV AUC {roc_auc_score(cc.pCR, p):.2f})")
ax.plot([0, 1], [0, 1], color=MUTED, lw=1, ls="--")
ax.set_xlabel("1 − specificity"); ax.set_ylabel("Sensitivity")
ax.set_title("Discrimination (cross-validated ROC)", loc="left", fontsize=11, color=INK)
ax.legend(loc="lower right", fontsize=8.5); ax.set_aspect("equal")

ax = axes[1]
for k in ["M0 Clinical", "M2 + Inter-regimen change"]:
    p = cvp[k]
    bins = pd.qcut(p, 5, duplicates="drop")
    g = pd.DataFrame({"p": p, "y": cc.pCR.values, "b": bins}).groupby("b", observed=True).agg(p=("p", "mean"), y=("y", "mean"), n=("y", "size"))
    lo, hi = proportion_confint((g.y * g.n).round(), g.n, method="wilson")
    ax.errorbar(g.p, g.y, yerr=[g.y - lo, hi - g.y], fmt="o", color=COLS[k], ms=7, mec="white", mew=1.5,
                ecolor=COLS[k], elinewidth=1.2, capsize=3, label=k)
    ax.plot(g.p, g.y, color=COLS[k], lw=1, alpha=0.6)
ax.plot([0, 1], [0, 1], color=MUTED, lw=1, ls="--")
ax.set_xlim(0, 0.9); ax.set_ylim(0, 0.9)
ax.set_xlabel("Predicted probability of pCR (quintile mean)"); ax.set_ylabel("Observed pCR rate")
ax.set_title("Calibration (cross-validated, quintiles, 95% CI)", loc="left", fontsize=11, color=INK)
ax.legend(loc="upper left", fontsize=8.5); ax.set_aspect("equal")
fig.tight_layout()
savefig(fig, "B2_pcr_model_roc_calibration.png")

# %%
def net_benefit(y, p, thr):
    y = np.asarray(y); n = len(y)
    tp = ((p >= thr) & (y == 1)).sum(); fp = ((p >= thr) & (y == 0)).sum()
    return tp / n - fp / n * thr / (1 - thr)

thr = np.linspace(0.05, 0.60, 56)
prev = cc.pCR.mean()
fig, ax = plt.subplots(figsize=(7.5, 4.3))
ax.plot(thr, [prev - (1 - prev) * t / (1 - t) for t in thr], color=MUTED, lw=1.2, ls="--", label="Assume everyone reaches pCR")
ax.axhline(0, color=INK, lw=1, label="Assume no one reaches pCR")
for k in ["M0 Clinical", "M2 + Inter-regimen change"]:
    ax.plot(thr, [net_benefit(cc.pCR, cvp[k], t) for t in thr], color=COLS[k], lw=2, label=k)
ax.set_ylim(-0.05, prev + 0.05)
ax.set_xlabel("Risk threshold for acting on a predicted pCR")
ax.set_ylabel("Net benefit")
ax.yaxis.grid(True, color=GRID)
ax.legend(fontsize=8.5, loc="upper right")
ax.set_title("Decision curve: mid-treatment MRI adds net benefit\nat risk thresholds above about 20% (cross-validated)",
             loc="left", fontsize=11, color=INK)
savefig(fig, "B3_pcr_decision_curve.png")

# %% [markdown]
# ## B5. Can pre-surgery MRI replace pathology for confirming pCR?
#
# If a complete radiologic response (no measurable tumor on pre-surgery MRI, LD = 0) reliably meant pCR, some patients might be spared surgery. Here the test is "LD = 0 on pre-surgery MRI" and the reference standard is pathologic pCR.

# %%
dx = d.dropna(subset=["LD4", "pCR"]).copy()
dx["mri_cr"] = (dx.LD4 == 0).astype(int)
tp = ((dx.mri_cr == 1) & (dx.pCR == 1)).sum(); fp = ((dx.mri_cr == 1) & (dx.pCR == 0)).sum()
fn = ((dx.mri_cr == 0) & (dx.pCR == 1)).sum(); tn = ((dx.mri_cr == 0) & (dx.pCR == 0)).sum()

def ci_row(name, k, n):
    lo, hi = proportion_confint(k, n, method="wilson")
    return dict(metric=name, estimate=k / n, lo=lo, hi=hi, k=k, n=n)

acc = pd.DataFrame([ci_row("Sensitivity (MRI CR among pCR)", tp, tp + fn),
                    ci_row("Specificity (MRI residual among no pCR)", tn, tn + fp),
                    ci_row("PPV (pCR among MRI CR)", tp, tp + fp),
                    ci_row("NPV (no pCR among MRI residual)", tn, tn + fn)])
acc[["estimate", "lo", "hi"]] = (acc[["estimate", "lo", "hi"]] * 100).round(1)
acc.to_csv(TAB / "B_presurgery_mri_accuracy.csv", index=False)
print(pd.DataFrame([[tp, fp], [fn, tn]], index=["MRI: no tumor", "MRI: residual"], columns=["pCR", "No pCR"]))
acc

# %% [markdown]
# ## B6. pCR, residual cancer burden and recurrence-free survival
#
# **Landmark design.** pCR is assessed at surgery, roughly six months after the start of chemotherapy. Comparing RFS from the start of chemotherapy by pCR status would credit the pCR group with event-free time before pCR was even known (immortal-time bias). Patients are therefore followed from a **6-month (183-day) landmark**: those with an RFS event or censoring before that point are excluded, and the clock restarts at the landmark.
#
# Analyses:
#
# - Kaplan–Meier curves and log-rank tests by pCR and by RCB class
# - Cox model: RFS ~ pCR + subtype + age, with a proportional-hazards check (Schoenfeld residuals)
# - Does inter-regimen MRI response add prognostic information beyond pCR?
# - Descriptive pCR hazard ratios within each subtype

# %%
LM = 183
s = d.dropna(subset=["RFS", "rfs_ind", "pCR", "subtype"]).copy()
excluded = (s.RFS <= LM).sum()
s = s[s.RFS > LM].copy()
s["t_years"] = (s.RFS - LM) / 365.25
s["event"] = s.rfs_ind.astype(int)
s["pCR"] = s.pCR.astype(int)
print(f"Landmark at {LM} days: excluded {excluded} patients (event or censoring before landmark); "
      f"analysed n = {len(s)}, RFS events = {s.event.sum()}")
print(f"Median follow-up after landmark (reverse Kaplan–Meier): "
      f"{KaplanMeierFitter().fit(s.t_years, 1 - s.event).median_survival_time_:.1f} years")

# %%
def km_panel(ax, groups, colors, horizon=5, direct=True):
    """Kaplan-Meier curves truncated at `horizon` years (few patients remain at risk afterwards)."""
    kmf = KaplanMeierFitter()
    at_risk = {}
    for (lab, sub), col in zip(groups, colors):
        kmf.fit(sub.t_years, sub.event)
        s5 = kmf.survival_function_at_times(horizon).iloc[0]
        lab5 = f"{lab}: {s5*100:.0f}% at {horizon} y"
        sf = kmf.survival_function_.iloc[:, 0]
        ci = kmf.confidence_interval_
        keep = sf.index <= horizon
        ax.step(sf.index[keep], sf[keep], where="post", color=col, lw=2, label=lab5)
        ax.fill_between(ci.index[keep], ci.iloc[keep, 0], ci.iloc[keep, 1], step="post", color=col, alpha=0.12, lw=0)
        ax.hlines(s5, sf.index[keep].max(), horizon, color=col, lw=2)
        if direct:
            ax.text(horizon + 0.08, s5, lab5.replace(": ", "\n"), va="center", fontsize=8.5, color=INK)
        at_risk[lab] = [int((sub.t_years >= t).sum()) for t in range(0, horizon + 1)]
    ax.set_xlim(0, horizon + (1.2 if direct else 0.1)); ax.set_ylim(0, 1.02)
    ax.set_xticks(range(horizon + 1))
    ax.set_xlabel("Years since 6-month landmark"); ax.set_ylabel("Recurrence-free survival")
    ax.yaxis.grid(True, color=GRID)
    if not direct:
        ax.legend(loc="lower left", fontsize=8.5)
    return at_risk


fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
g_pcr = [("pCR", s[s.pCR == 1]), ("No pCR", s[s.pCR == 0])]
ar1 = km_panel(axes[0], g_pcr, [ORANGE, BLUE])
lr1 = logrank_test(s[s.pCR == 1].t_years, s[s.pCR == 0].t_years, s[s.pCR == 1].event, s[s.pCR == 0].event)
axes[0].set_title(f"By pCR   (unadjusted log-rank p = {fmt_p(lr1.p_value)})", loc="left", fontsize=10.5, color=INK)

sr = s.dropna(subset=["RCB"])
rcb_levels = ["RCB 0 (pCR)", "RCB I", "RCB II", "RCB III"]
ar2 = km_panel(axes[1], [(r, sr[sr.RCB == r]) for r in rcb_levels], RAMP, direct=False)
lr2 = multivariate_logrank_test(sr.t_years, sr.RCB, sr.event)
axes[1].set_title(f"By residual cancer burden   (log-rank p = {fmt_p(lr2.p_value)})", loc="left", fontsize=10.5, color=INK)
fig.suptitle("Residual disease after chemotherapy, especially RCB III, marks higher recurrence risk", x=0.01, ha="left", fontsize=12, color=INK)
fig.tight_layout()
savefig(fig, "B4_km_rfs_pcr_rcb.png")
print("Numbers at risk (years 0–5):")
display(pd.DataFrame({**ar1, **ar2}, index=[f"{t} y" for t in range(6)]).T)

# %%
s["age10"] = s.age / 10
cox_df = pd.get_dummies(s[["t_years", "event", "pCR", "age10", "subtype"]], columns=["subtype"], drop_first=False, dtype=float)
cox_df = cox_df.drop(columns="subtype_HR+/HER2−")          # reference category
cph = CoxPHFitter().fit(cox_df, "t_years", "event")
cox_tab = cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]]
cox_tab.columns = ["HR", "lo", "hi", "p"]
cox_tab.round(3).to_csv(TAB / "B_cox_rfs_pcr.csv")
print(f"Cox model (n = {len(cox_df)}, events = {int(cox_df.event.sum())}), C-index = {cph.concordance_index_:.3f}")
display(cox_tab.round(3))

# Proportional-hazards check: Schoenfeld-residual test against rank-transformed time
ph = proportional_hazard_test(cph, cox_df, time_transform="rank").summary[["test_statistic", "p"]]
print("Proportional-hazards test (Schoenfeld residuals):")
display(ph.round(3))

# %% [markdown]
# Triple-negative tumors recur early and then plateau, so their hazard relative to HR+/HER2− is not constant over time and the proportional-hazards test flags subtype. Subtype is a confounder here, not the effect of interest, so the standard remedy is to **stratify the Cox model by subtype**: each subtype gets its own baseline hazard, and pCR keeps a single hazard ratio.

# %%
strat_df = s[["t_years", "event", "pCR", "age10", "subtype"]].copy()
cph_s = CoxPHFitter().fit(strat_df, "t_years", "event", strata=["subtype"])
r_s = cph_s.summary.loc["pCR"]
print(f"Subtype-stratified Cox: pCR HR = {r_s['exp(coef)']:.2f} "
      f"(95% CI {r_s['exp(coef) lower 95%']:.2f}–{r_s['exp(coef) upper 95%']:.2f}), p = {fmt_p(r_s['p'])}")
display(proportional_hazard_test(cph_s, strat_df, time_transform="rank").summary[["test_statistic", "p"]].round(3))
cph_s.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3).to_csv(TAB / "B_cox_rfs_pcr_stratified.csv")

# %% [markdown]
# ### Does MRI response add prognostic information beyond pCR?

# %%
s2 = s.dropna(subset=["chg3"]).copy()
s2["chg3_10"] = s2.chg3 / 10
base_cols = ["t_years", "event", "pCR", "age10", "subtype"]
c_a = CoxPHFitter().fit(s2[base_cols], "t_years", "event", strata=["subtype"])
c_b = CoxPHFitter().fit(s2[base_cols + ["chg3_10"]], "t_years", "event", strata=["subtype"])
lr = 2 * (c_b.log_likelihood_ - c_a.log_likelihood_)
hr = c_b.summary.loc["chg3_10"]
print(f"n = {len(s2)}, events = {int(s2.event.sum())}")
print(f"Inter-regimen LD change, HR per +10% (less shrinkage) adjusted for pCR and age, stratified by subtype: "
      f"{hr['exp(coef)']:.2f} (95% CI {hr['exp(coef) lower 95%']:.2f}–{hr['exp(coef) upper 95%']:.2f}); "
      f"LR test p = {fmt_p(stats.chi2.sf(lr, 1))}")
print(f"C-index without MRI {c_a.concordance_index_:.3f} → with MRI {c_b.concordance_index_:.3f}")
pd.DataFrame({"model": ["pCR + subtype + age", "+ inter-regimen MRI change"],
              "C_index": [c_a.concordance_index_, c_b.concordance_index_]}).round(3).to_csv(TAB / "B_cox_mri_added.csv", index=False)

# %% [markdown]
# ### pCR and RFS within each subtype (descriptive)
#
# The prognostic value of pCR is known to differ by subtype. With about 20 events per subtype, these estimates are imprecise and only descriptive. A formal interaction test is reported alongside.

# %%
rows = []
for sb in SUBTYPES:
    ss = s[s.subtype == sb]
    base_row = dict(subtype=sb, n=len(ss), events=int(ss.event.sum()), pcr_n=int(ss.pCR.sum()),
                    pcr_events=int(ss[ss.pCR == 1].event.sum()))
    if base_row["pcr_events"] == 0:
        # No events among pCR patients: the hazard ratio is not estimable (it would be 0 with an infinite CI)
        rows.append({**base_row, "HR": np.nan, "lo": np.nan, "hi": np.nan, "note": "not estimable: no events after pCR"})
        continue
    c = CoxPHFitter().fit(ss[["t_years", "event", "pCR"]], "t_years", "event")
    r = c.summary.loc["pCR"]
    rows.append({**base_row, "HR": r["exp(coef)"], "lo": r["exp(coef) lower 95%"], "hi": r["exp(coef) upper 95%"], "note": ""})
sub_hr = pd.DataFrame(rows)

ci_ = pd.get_dummies(s[["t_years", "event", "pCR", "subtype"]], columns=["subtype"], dtype=float).drop(columns="subtype_HR+/HER2−")
ci_int = ci_.copy()
for c_ in [c for c in ci_.columns if c.startswith("subtype_")]:
    ci_int[f"pCR_x_{c_}"] = ci_int.pCR * ci_int[c_]
m_main = CoxPHFitter().fit(ci_, "t_years", "event")
m_int = CoxPHFitter().fit(ci_int, "t_years", "event")
p_int = stats.chi2.sf(2 * (m_int.log_likelihood_ - m_main.log_likelihood_), 2)
print(f"pCR × subtype interaction: LR p = {fmt_p(p_int)}")
sub_hr.round(3).to_csv(TAB / "B_pcr_hr_by_subtype.csv", index=False)
sub_hr.round(2)

# %% [markdown]
# ## B7. Summary

# %%
m2 = ors[(ors.model == "M2 + Inter-regimen change") & ors.term.str.startswith("Inter")].iloc[0]
lr_m2 = 2 * (fits["M2 + Inter-regimen change"].llf - fits["M0 Clinical"].llf)
pcr_hr = pd.Series({"HR": r_s["exp(coef)"], "lo": r_s["exp(coef) lower 95%"], "hi": r_s["exp(coef) upper 95%"], "p": r_s["p"]})
print("KEY RESULTS — I-SPY1")
print(f"• pCR: {int(d.pCR.sum())}/{int(d.pCR.notna().sum())} ({d.pCR.mean()*100:.0f}%)")
print(f"• Inter-regimen MRI change: OR {m2.OR:.2f} per +10% (95% CI {m2.lo:.2f}–{m2.hi:.2f}); "
      f"LR vs clinical model p = {fmt_p(stats.chi2.sf(lr_m2, 1))}")
print(f"• Optimism-corrected AUC: clinical {val.loc['M0 Clinical','AUC corrected']:.2f} → "
      f"+ inter-regimen MRI {val.loc['M2 + Inter-regimen change','AUC corrected']:.2f}")
print(f"• Pre-surgery MRI 'no tumor' for pCR: sensitivity {acc.estimate[0]:.0f}%, specificity {acc.estimate[1]:.0f}%, "
      f"PPV {acc.estimate[2]:.0f}%")
print(f"• Landmark Cox (stratified by subtype): pCR HR {pcr_hr.HR:.2f} (95% CI {pcr_hr.lo:.2f}–{pcr_hr.hi:.2f}), p = {fmt_p(pcr_hr.p)}")
print(f"Figures: {FIG}\nTables: {TAB}")
