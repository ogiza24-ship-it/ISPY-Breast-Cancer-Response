# %% [markdown]
# # Part A. I-SPY2: Treatment Effects on Pathologic Complete Response by Receptor Subtype
#
# **Data:** I-SPY2 Imaging Cohort 1 clinical data (TCIA), n = 985 patients treated with neoadjuvant therapy, 2010–2016.
# **Endpoint:** pathologic complete response (pCR) after neoadjuvant therapy.
#
# **Question.** Within each HR/HER2 receptor subtype, which experimental arms show higher pCR than the trial's shared control, and how confident can we be given the small arm sizes?
#
# **Why subtype-stratified analysis is required.** HER2-targeted arms (trastuzumab, pertuzumab, T-DM1) were given only to HER2-positive patients, and HER2-negative arms only to HER2-negative patients. Baseline pCR rates also differ strongly by subtype. Pooled "best arm" rankings therefore compare different diseases, not different treatments. Every comparison below is made **within a subtype, against that subtype's control**:
#
# | Stratum | Control arm |
# |---|---|
# | HER2-negative | Paclitaxel |
# | HER2-positive | Paclitaxel + Trastuzumab |
#
# **Design caveat.** I-SPY2 used adaptive randomization: arms opened and closed at different times and were assigned with subtype-dependent probabilities. Enrollment dates are not in this file, so concurrent controls cannot be identified. All estimates here are descriptive and exploratory, not confirmatory.

# %%
try:
    from IPython.display import display
except ImportError:          # plain Python without IPython: fall back to print
    display = print
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.stats.proportion import proportion_confint, confint_proportions_2indep
from statsmodels.stats.multitest import multipletests
from scipy import stats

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
xlsx = [f for f in sorted(DATA.glob("*.xlsx")) if "spy2" in f.name.lower().replace("-", "")]
if not xlsx:
    raise FileNotFoundError(f"Put the I-SPY2 clinical workbook (.xlsx) in {DATA}")
DATA_PATH = xlsx[0]
RNG = np.random.default_rng(2026)

BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 110})
pd.set_option("display.width", 160)

raw = pd.read_excel(DATA_PATH)
print(raw.shape)
display(raw.head())

# %% [markdown]
# ## 1. Data quality and cleaning
#
# Checks: duplicate IDs, missing values, coding of binary variables, and free-text categories.
# `MP` is the MammaPrint risk class: 0 = High1, 1 = High2 (ultra-high risk). All I-SPY2 patients are MammaPrint high risk, so MP separates two levels of high risk.

# %%
print("Duplicate patient IDs:", raw.Patient_ID.duplicated().sum())
print("\nMissing values:"); print(raw.isna().sum()[raw.isna().sum() > 0])
print("\nRaw menopausal-status labels:", raw.menopausal_status.nunique())
print("Raw race labels:", raw.Race.nunique())

# %% [markdown]
# The free-text fields contain the same category written in different ways (for example `Premenopausal(<6 months…` and `Premenopausal(< 6 months…`, or `Asian;White` and `Asian,White`). Cross-tabulating them as-is would split one group into several. They are harmonized below.

# %%
d = raw.copy()

def meno(s):
    if pd.isna(s): return np.nan
    s = s.lower()
    if s.startswith("pre"): return "Premenopausal"
    if s.startswith("peri"): return "Perimenopausal"
    if s.startswith("post"): return "Postmenopausal"
    if "age > 50" in s: return "Not applicable, age > 50"
    if "age < 50" in s: return "Not applicable, age < 50"
    return "Other"

def race(s):
    if pd.isna(s): return np.nan
    if ";" in s or "," in s: return "Multiple / other"
    if s == "White": return "White"
    if s.startswith("Black"): return "Black"
    if s == "Asian": return "Asian"
    return "Multiple / other"

d["menopause"] = d.menopausal_status.map(meno)
d["race_grp"] = d.Race.map(race)
d["hispanic"] = (d.ethnicity == "Hispanic or Latino").astype(float).where(d.ethnicity.notna())
d["subtype"] = d.HR.map({1: "HR+", 0: "HR−"}) + "/" + d.HER2.map({1: "HER2+", 0: "HER2−"})
d["MP_class"] = d.MP.map({0: "High1", 1: "High2"})
d["control"] = np.where(d.HER2 == 1, "Paclitaxel + Trastuzumab", "Paclitaxel")
d["is_control"] = d.Arm == d.control

SUBTYPES = ["HR+/HER2−", "HR−/HER2−", "HR+/HER2+", "HR−/HER2+"]
print(d.menopause.value_counts(dropna=False), "\n")
print(d.race_grp.value_counts(dropna=False))

# %%
# Arm × subtype allocation: shows which comparisons are possible at all
alloc = pd.crosstab(d.Arm, d.subtype)[SUBTYPES]
alloc.to_csv(TAB / "A_arm_by_subtype_counts.csv")
display(alloc)

# %% [markdown]
# ## 2. Table 1: cohort characteristics by pCR
#
# Continuous variables: median (IQR), Mann–Whitney U test. Categorical variables: n (%), chi-square test.

# %%
def table1(df, by="pCR"):
    rows = []
    g = {k: v for k, v in df.groupby(by)}
    n0, n1 = len(g[0]), len(g[1])
    rows.append(("N", f"{len(df)}", f"{n0}", f"{n1}", ""))
    a0, a1 = g[0].Age_at_Screening.dropna(), g[1].Age_at_Screening.dropna()
    q = lambda x: f"{x.median():.0f} ({x.quantile(.25):.0f}–{x.quantile(.75):.0f})"
    rows.append(("Age, years", q(df.Age_at_Screening.dropna()), q(a0), q(a1),
                 f"{stats.mannwhitneyu(a0, a1).pvalue:.3f}"))
    for var, label in [("subtype", "Receptor subtype"), ("MP_class", "MammaPrint"),
                       ("menopause", "Menopausal status"), ("race_grp", "Race")]:
        ct = pd.crosstab(df[var], df[by])
        p = stats.chi2_contingency(ct)[1]
        rows.append((label, "", "", "", f"{p:.3g}" if p >= 0.001 else "<0.001"))
        for lvl in ct.index:
            tot = ct.loc[lvl].sum()
            rows.append((f"   {lvl}", f"{tot} ({tot/len(df)*100:.0f}%)",
                         f"{ct.loc[lvl,0]} ({ct.loc[lvl,0]/n0*100:.0f}%)",
                         f"{ct.loc[lvl,1]} ({ct.loc[lvl,1]/n1*100:.0f}%)", ""))
    return pd.DataFrame(rows, columns=["Characteristic", "Overall", "No pCR", "pCR", "p"]).set_index("Characteristic")

t1 = table1(d)
t1.to_csv(TAB / "A_table1_by_pcr.csv")
display(t1)

# %% [markdown]
# ## 3. Baseline biology: pCR by subtype and MammaPrint class
#
# Before looking at treatments, it is worth quantifying how much pCR varies with tumor biology alone. Intervals are 95% Wilson confidence intervals, which behave better than the normal approximation for small groups and rates near 0 or 1.

# %%
def wilson(k, n):
    lo, hi = proportion_confint(k, n, method="wilson")
    return lo, hi

bio = (d.groupby(["subtype", "MP_class"]).pCR.agg(n="size", pcr="sum").reset_index())
bio["rate"] = bio.pcr / bio.n
bio[["lo", "hi"]] = bio.apply(lambda r: pd.Series(wilson(r.pcr, r.n)), axis=1)
bio.to_csv(TAB / "A_pcr_by_subtype_mp.csv", index=False)

fig, ax = plt.subplots(figsize=(8, 4.2))
x = np.arange(len(SUBTYPES)); w = 0.36
for i, (mp, col) in enumerate([("High1", BLUE), ("High2", ORANGE)]):
    sub = bio[bio.MP_class == mp].set_index("subtype").loc[SUBTYPES]
    xi = x + (i - 0.5) * w
    ax.bar(xi, sub.rate * 100, w - 0.03, color=col, label=f"MammaPrint {mp}", zorder=2)
    ax.errorbar(xi, sub.rate * 100, yerr=[(sub.rate - sub.lo) * 100, (sub.hi - sub.rate) * 100],
                fmt="none", ecolor=INK, elinewidth=1, capsize=3, zorder=3)
    for xx, r, n in zip(xi, sub.rate, sub.n):
        ax.text(xx, 2, f"n={n}", ha="center", va="bottom", fontsize=8, color="white", zorder=4)
ax.set_xticks(x, SUBTYPES); ax.set_ylabel("pCR rate (%)"); ax.set_ylim(0, 100)
ax.yaxis.grid(True, color=GRID, zorder=0); ax.legend(frameon=False, loc="upper left")
ax.set_title("pCR varies roughly six-fold with tumor biology before any treatment effect",
             loc="left", fontsize=11, color=INK)
fig.tight_layout(); fig.savefig(FIG / "A1_pcr_by_subtype_mammaprint.png", dpi=200); plt.show()

# Formal check: does MammaPrint add information beyond HR and HER2?
m0 = smf.logit("pCR ~ HR + HER2", d).fit(disp=0)
m1 = smf.logit("pCR ~ HR + HER2 + MP", d).fit(disp=0)
lr = 2 * (m1.llf - m0.llf)
print(f"MammaPrint High2 vs High1, adjusted OR = {np.exp(m1.params.MP):.2f} "
      f"(95% CI {np.exp(m1.conf_int().loc['MP',0]):.2f}–{np.exp(m1.conf_int().loc['MP',1]):.2f}); "
      f"LR test p = {stats.chi2.sf(lr, 1):.2g}")

# %% [markdown]
# ## 4. Treatment effects within subtype: frequentist estimates
#
# For every experimental arm in every subtype where it enrolled patients, the arm is compared with the subtype's control:
#
# - **Risk difference** (arm − control) with Newcombe 95% CI
# - **Fisher's exact test**, then **Holm** (family-wise error) and **Benjamini–Hochberg** (false discovery rate) adjustment across all comparisons
# - Cells with fewer than 10 patients in the arm are kept in the table but flagged, because their estimates are unstable

# %%
rows = []
for s in SUBTYPES:
    ds = d[d.subtype == s]
    ctrl_name = ds.control.iloc[0]
    c = ds[ds.Arm == ctrl_name]
    kc, nc = c.pCR.sum(), len(c)
    for arm, g in ds[ds.Arm != ctrl_name].groupby("Arm"):
        ka, na = g.pCR.sum(), len(g)
        rd_lo, rd_hi = confint_proportions_2indep(ka, na, kc, nc, method="newcomb", compare="diff")
        p = stats.fisher_exact([[ka, na - ka], [kc, nc - kc]])[1]
        rows.append(dict(subtype=s, arm=arm, control=ctrl_name, n_arm=na, pcr_arm=ka, rate_arm=ka/na,
                         n_ctrl=nc, pcr_ctrl=kc, rate_ctrl=kc/nc, rd=ka/na - kc/nc,
                         rd_lo=rd_lo, rd_hi=rd_hi, p_fisher=p, small=na < 10))
eff = pd.DataFrame(rows)
eff["p_holm"] = multipletests(eff.p_fisher, method="holm")[1]
eff["q_bh"] = multipletests(eff.p_fisher, method="fdr_bh")[1]
print(f"{len(eff)} arm-vs-control comparisons across {eff.subtype.nunique()} subtypes")

show = eff.assign(**{c: (eff[c] * 100).round(1) for c in ["rate_arm", "rate_ctrl", "rd", "rd_lo", "rd_hi"]},
                  p_fisher=eff.p_fisher.round(4), p_holm=eff.p_holm.round(3), q_bh=eff.q_bh.round(3))
show.sort_values(["subtype", "rd"], ascending=[True, False]).to_csv(TAB / "A_arm_vs_control_frequentist.csv", index=False)
display(show.sort_values(["subtype", "rd"], ascending=[True, False])[
    ["subtype", "arm", "n_arm", "rate_arm", "n_ctrl", "rate_ctrl", "rd", "rd_lo", "rd_hi", "p_fisher", "p_holm", "q_bh", "small"]])

# %% [markdown]
# ## 5. Treatment effects within subtype: Bayesian probability of superiority
#
# I-SPY2 itself made decisions with Bayesian probabilities, not p-values: an arm "graduated" in a subtype signature when its predicted probability of success in a confirmatory trial reached 85%. A simplified analogue is computed here.
#
# For each arm and its control, pCR probability gets an independent Beta(1, 1) prior, which updates to a Beta(1 + pCR, 1 + non-pCR) posterior. From 200,000 posterior draws:
#
# - **P(arm > control)**: posterior probability that the arm's true pCR rate exceeds control
# - **Posterior median difference** with 95% credible interval
#
# This is not the trial's actual model, which was a hierarchical model with time-machine adjustment for non-concurrent controls and longitudinal MRI imputation. It answers a more intuitive question than a p-value, though: given these data, how likely is it that this arm is better?

# %%
N_DRAW = 200_000
post = []
for _, r in eff.iterrows():
    pa = RNG.beta(1 + r.pcr_arm, 1 + r.n_arm - r.pcr_arm, N_DRAW)
    pc = RNG.beta(1 + r.pcr_ctrl, 1 + r.n_ctrl - r.pcr_ctrl, N_DRAW)
    diff = pa - pc
    post.append(dict(p_superior=(diff > 0).mean(), diff_med=np.median(diff),
                     cri_lo=np.quantile(diff, .025), cri_hi=np.quantile(diff, .975)))
eff = pd.concat([eff, pd.DataFrame(post)], axis=1)
eff.to_csv(TAB / "A_arm_vs_control_full.csv", index=False)

display((eff.assign(p_superior=eff.p_superior.round(3),
            **{c: (eff[c] * 100).round(1) for c in ["diff_med", "cri_lo", "cri_hi"]})
    .sort_values(["subtype", "p_superior"], ascending=[True, False])
    [["subtype", "arm", "n_arm", "p_superior", "diff_med", "cri_lo", "cri_hi", "small"]]))

# %% [markdown]
# ## 6. Forest plot: risk difference versus control, by subtype

# %%
plot = eff[~eff.small].copy()
plot["order"] = plot.subtype.map({s: i for i, s in enumerate(SUBTYPES)})
plot = plot.sort_values(["order", "rd"], ascending=[True, True])

fig, axes = plt.subplots(len(SUBTYPES), 1, figsize=(9, 11),
                         gridspec_kw={"height_ratios": [max(1, (plot.subtype == s).sum()) for s in SUBTYPES]},
                         sharex=True)
for ax, s in zip(axes, SUBTYPES):
    p = plot[plot.subtype == s].sort_values("rd")
    y = np.arange(len(p))
    strong = p.p_superior >= 0.85
    ax.axvline(0, color=MUTED, lw=1, zorder=1)
    ax.hlines(y, p.rd_lo * 100, p.rd_hi * 100, color=np.where(strong, ORANGE, BLUE), lw=2, zorder=2)
    ax.scatter(p.rd * 100, y, s=np.clip(p.n_arm, 10, 80) * 1.4, color=np.where(strong, ORANGE, BLUE),
               edgecolor="white", linewidth=1.5, zorder=3)
    ax.set_yticks(y, [f"{a.replace('Paclitaxel + ', 'P + ')}  (n={n})" for a, n in zip(p.arm, p.n_arm)], fontsize=9)
    for yy, ps in zip(y, p.p_superior):
        ax.text(1.01, yy, f"{ps:.2f}", transform=ax.get_yaxis_transform(), va="center", fontsize=9, color=INK)
    ctrl = p.control.iloc[0].replace("Paclitaxel + ", "P + ")
    ax.set_title(f"{s}   control: {ctrl}, pCR {p.rate_ctrl.iloc[0]*100:.0f}% (n={p.n_ctrl.iloc[0]})",
                 loc="left", fontsize=10, color=INK)
    ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_ylim(-0.7, len(p) - 0.3)
axes[0].text(1.01, 1.02, "P(arm >\ncontrol)", transform=axes[0].transAxes, fontsize=8, color=MUTED, va="bottom")
axes[-1].set_xlabel("Difference in pCR rate vs control, percentage points (95% Newcombe CI)")
fig.suptitle("Experimental arm vs subtype control. Orange: posterior P(arm > control) ≥ 0.85",
             x=0.02, ha="left", fontsize=11, color=INK)
fig.tight_layout(); fig.savefig(FIG / "A2_forest_arm_vs_control.png", dpi=200, bbox_inches="tight"); plt.show()
print("Arms with n < 10 in a subtype are omitted from the plot (see tables).")

# %% [markdown]
# ## 7. Adjusted models and treatment-by-HR interaction
#
# Within each HER2 stratum, a logistic model estimates each arm's odds ratio versus control, adjusted for HR status and MammaPrint class:
#
# `pCR ~ Arm + HR + MP`
#
# A likelihood-ratio test then asks whether arm effects differ between HR+ and HR− patients (`Arm × HR` interaction). If they do, the subtype-specific estimates above are the right summary and a pooled HER2-stratum OR would be misleading.

# %%
or_rows, inter = [], []
for her2, ctrl in [(0, "Paclitaxel"), (1, "Paclitaxel + Trastuzumab")]:
    ds = d[d.HER2 == her2].copy()
    # drop arms with < 10 patients in this stratum to keep the model estimable
    keep = ds.Arm.value_counts()[lambda s: s >= 10].index
    ds = ds[ds.Arm.isin(keep)]
    f_main = f"pCR ~ C(Arm, Treatment('{ctrl}')) + HR + MP"
    m = smf.logit(f_main, ds).fit(disp=0)
    ci = m.conf_int()
    for term in m.params.index:
        if term.startswith("C(Arm"):
            arm = term.split("[T.")[1].rstrip("]")
            or_rows.append(dict(stratum="HER2+" if her2 else "HER2−", arm=arm, OR=np.exp(m.params[term]),
                                lo=np.exp(ci.loc[term, 0]), hi=np.exp(ci.loc[term, 1]), p=m.pvalues[term]))
    # interaction: only arms observed in both HR groups within this stratum
    both = ds.groupby("Arm").HR.nunique()[lambda s: s == 2].index
    di = ds[ds.Arm.isin(both)]
    mA = smf.logit(f_main, di).fit(disp=0)
    mB = smf.logit(f"pCR ~ C(Arm, Treatment('{ctrl}')) * HR + MP", di).fit(disp=0)
    lr = 2 * (mB.llf - mA.llf); df_ = mB.df_model - mA.df_model
    inter.append(dict(stratum="HER2+" if her2 else "HER2−", LR=lr, df=int(df_), p=stats.chi2.sf(lr, df_)))

ors = pd.DataFrame(or_rows).round(3)
ors.to_csv(TAB / "A_adjusted_or_by_her2_stratum.csv", index=False)
display(ors.sort_values(["stratum", "OR"], ascending=[True, False]))
display(pd.DataFrame(inter).round(4))

# %% [markdown]
# ## 8. Why naive ranking misleads
#
# The table below puts the pooled "best arm" view (ranking arms by raw pCR within HR status only, ignoring HER2) next to the subtype-correct comparison against control. An arm can top a pooled ranking simply because it enrolled the subtypes with the highest baseline pCR.

# %%
naive = (d.groupby(["HR", "Arm"]).pCR.agg(n="size", rate="mean").reset_index()
           .sort_values(["HR", "rate"], ascending=[True, False]))
naive["rank_within_HR"] = naive.groupby("HR").rate.rank(ascending=False, method="min").astype(int)
naive["HER2_mix"] = naive.apply(lambda r: f"{(d[(d.HR==r.HR)&(d.Arm==r.Arm)].HER2.mean()*100):.0f}% HER2+", axis=1)
display(naive.assign(rate=(naive.rate * 100).round(1)).head(8))

# %% [markdown]
# ## 9. Summary and limitations
#
# **Findings** (see printed summary below for the numbers):
#
# 1. Tumor biology alone drives large differences in pCR. HR status, HER2 status and MammaPrint class are all strongly associated with pCR, and MammaPrint High2 adds information beyond HR/HER2.
# 2. Treatment comparisons are only meaningful within subtype against the matching control. Pooled rankings mix HER2-targeted and non-targeted arms.
# 3. Several arms show a high posterior probability of improving pCR in specific subtypes, but most individual comparisons do not survive multiplicity adjustment. That is expected with 15–50 patients per arm-subtype cell, and it is why I-SPY2 used Bayesian borrowing rather than per-cell hypothesis tests.
#
# **Limitations**
#
# - **Non-concurrent controls.** Enrollment dates are unavailable, so arms are compared with all controls in the subtype, including patients enrolled years apart. The trial's own analysis adjusted for this.
# - **Adaptive randomization.** Allocation probabilities depended on accumulating results, so arm groups are not simple random samples.
# - **Small cells.** Many arm-subtype combinations have fewer than 30 patients, which gives wide intervals and sensitivity to a few outcomes.
# - **Endpoint.** pCR is a surrogate. Its link to long-term survival is examined separately in the I-SPY1 analysis.
# - **Simplified Bayesian model.** Independent Beta(1,1) priors with no borrowing across subtypes, no longitudinal MRI model, and no prediction of phase 3 success.

# %%
top = eff[(~eff.small)].sort_values("p_superior", ascending=False)
print("Comparisons with posterior P(arm > control) >= 0.85:")
for _, r in top[top.p_superior >= 0.85].iterrows():
    print(f"  {r.subtype:10s} {r.arm:40s} pCR {r.rate_arm*100:4.0f}% vs {r.rate_ctrl*100:4.0f}%  "
          f"RD {r.rd*100:+5.1f} pp [{r.rd_lo*100:+.0f}, {r.rd_hi*100:+.0f}]  P(sup)={r.p_superior:.3f}  Holm p={r.p_holm:.3f}")
print(f"\nSignificant after Holm: {(eff.p_holm < 0.05).sum()} of {len(eff)};  after BH (q<0.10): {(eff.q_bh < 0.10).sum()} of {len(eff)}")
print(f"Figures: {FIG}\nTables: {TAB}")
