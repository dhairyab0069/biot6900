# %% [markdown]
# # Part 4: Survival, stratification and a trial-size check (Lab 12 methods)
#
# Parts 1 and 3 used a yes/no label (died within 5 years) and so had to leave out every patient censored before
# 5 years. Survival methods keep them: a patient followed for 3 years without dying still tells us they lived
# 3 years. Here: Kaplan-Meier by stage, a Cox model on clinical data and RNA, risk groups from out-of-fold
# predictions, and how many events and patients a trial enriched for the high-risk group would need.

# %%
import os, sys, json, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "..")  # common.py
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.stats import norm
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import multivariate_logrank_test, logrank_test
from lifelines.utils import concordance_index
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
import common as C

surv = C.survival()
clin = C.clinical()
rna = C.omics("rna_hiseq")
df = surv.join(clin, how="inner")
df = df[df["time"] > 0]
print("primary-tumour patients with survival:", len(df), "| deaths:", int(df.event.sum()),
      f"| median follow-up {df.time.median()/365.25:.1f} years")
print("patients with a 5-year yes/no label (Parts 1 and 3 could only use these):", len(C.five_year_label(surv)))

# %% [markdown]
# ## A. Kaplan-Meier by stage

# %%
st = df.dropna(subset=["stage"])
lr_stage = multivariate_logrank_test(st["time"], st["stage"], st["event"])
print(f"log-rank across stages: chi2 = {lr_stage.test_statistic:.1f}, p = {lr_stage.p_value:.2e}")
km5 = {}
for s in sorted(st.stage.unique()):
    k = KaplanMeierFitter().fit(st.loc[st.stage == s, "time"], st.loc[st.stage == s, "event"])
    km5[int(s)] = (int((st.stage == s).sum()), round(float(k.survival_function_at_times(C.FIVE_YEARS).iloc[0]), 3))
print("stage: (n, 5-year survival)", km5)

# %% [markdown]
# ## B. Cox models, 5-fold cross-validated concordance (C-index), repeated 5 times
# Clinical only versus clinical + RNA (30 principal components of the 2000 most variable genes, fitted on train folds).

# %%
CLIN_COLS = ["age", "stage", "nodes_pos", "er_pos", "pr_pos", "her2_pos"]
d = df.dropna(subset=["age", "stage"]).copy()
d = d[d.index.isin(rna.index)]
Xr = rna.loc[d.index].values
print("patients for the Cox models:", len(d), "| deaths:", int(d.event.sum()))

def fold_frames(tr, te, use_rna):
    a = d.iloc[tr][CLIN_COLS].copy(); b = d.iloc[te][CLIN_COLS].copy()
    med = a.median(); a, b = a.fillna(med), b.fillna(med)
    sc = StandardScaler().fit(a); a = pd.DataFrame(sc.transform(a), columns=CLIN_COLS); b = pd.DataFrame(sc.transform(b), columns=CLIN_COLS)
    if use_rna:
        keep = np.argsort(Xr[tr].var(0))[-2000:]
        s2 = StandardScaler().fit(Xr[tr][:, keep]); p = PCA(10, random_state=C.SEED).fit(s2.transform(Xr[tr][:, keep]))
        ra, rb = p.transform(s2.transform(Xr[tr][:, keep])), p.transform(s2.transform(Xr[te][:, keep]))
        for j in range(ra.shape[1]): a[f"rna_pc{j+1}"], b[f"rna_pc{j+1}"] = ra[:, j], rb[:, j]
    for frame, idx in [(a, tr), (b, te)]:
        frame["time"], frame["event"] = d["time"].values[idx], d["event"].values[idx]
    return a, b

cidx = {"clinical": [], "clinical + RNA": []}
oof_risk = np.zeros(len(d))
for rep in range(5):
    for tr, te in KFold(5, shuffle=True, random_state=rep).split(d):
        for name, use_rna in [("clinical", False), ("clinical + RNA", True)]:
            a, b = fold_frames(tr, te, use_rna)
            m = CoxPHFitter(penalizer=0.1).fit(a, "time", "event")
            risk = m.predict_partial_hazard(b).values
            cidx[name].append(concordance_index(b["time"], -risk, b["event"]))
            if rep == 0 and use_rna: oof_risk[te] = risk
for k, v in cidx.items(): print(f"{k:16s} C-index {np.mean(v):.3f} ± {np.std(v):.3f}")

# %% [markdown]
# ## C. Risk groups from out-of-fold predictions (clinical + RNA), high vs low (split at the median)
# Each patient's risk comes from a model that never saw that patient, so the curves are not fitted to themselves.

# %%
high = oof_risk > np.median(oof_risk)
lr_grp = logrank_test(d.time[high], d.time[~high], d.event[high], d.event[~high])
g = pd.DataFrame({"time": d.time.values, "event": d.event.values, "high": high.astype(int)})
hr = float(np.exp(CoxPHFitter().fit(g, "time", "event").params_["high"]))
k_hi = KaplanMeierFitter().fit(d.time[high], d.event[high]); k_lo = KaplanMeierFitter().fit(d.time[~high], d.event[~high])
s5_hi, s5_lo = float(k_hi.survival_function_at_times(C.FIVE_YEARS).iloc[0]), float(k_lo.survival_function_at_times(C.FIVE_YEARS).iloc[0])
print(f"high vs low risk: HR = {hr:.2f}, log-rank p = {lr_grp.p_value:.2e}, 5-year survival {s5_hi:.2f} vs {s5_lo:.2f}")
print("This marker is prognostic (who does worse). TCGA has no randomised treatment arms, so it cannot show who benefits from a treatment (predictive).")

# %% [markdown]
# ## C1. The log-rank test worked out from its formulas (checks lifelines)
# At each distinct event time t_j: n = patients still at risk, d = events at t_j, n_g = at risk in group g.
# Expected events in group g if every group had the same survival: E_g = sum_j d * n_g / n.
# Variance-covariance (hypergeometric): V_gh += d (n - d) / (n - 1) * [ (n_g / n) 1(g = h) - n_g n_h / n^2 ].
# Test statistic: chi2 = (O - E)' V^-1 (O - E), dropping one group (O - E sums to zero), on K - 1 degrees of freedom.

# %%
from scipy.stats import chi2 as chi2_dist

def logrank_by_hand(time, event, group):
    time, event, group = np.asarray(time, float), np.asarray(event, int), np.asarray(group)
    levels = np.unique(group); K = len(levels)
    O = np.zeros(K); E = np.zeros(K); V = np.zeros((K, K))
    for tj in np.unique(time[event == 1]):
        at_risk = time >= tj; n = at_risk.sum(); d = ((time == tj) & (event == 1)).sum()
        n_g = np.array([(at_risk & (group == k)).sum() for k in levels])
        O += np.array([((time == tj) & (event == 1) & (group == k)).sum() for k in levels])
        E += d * n_g / n
        if n > 1:
            V += d * (n - d) / (n - 1) * (np.diag(n_g / n) - np.outer(n_g, n_g) / n**2)
    diff = (O - E)[:-1]
    stat = float(diff @ np.linalg.inv(V[:-1, :-1]) @ diff)
    return pd.DataFrame({"n": [int((group == k).sum()) for k in levels], "observed O": O.astype(int),
                         "expected E": E.round(1), "O - E": (O - E).round(1)}, index=levels), stat, float(chi2_dist.sf(stat, K - 1))

hand = {}
for name, (tt, ee, gg, ref) in {"stage I to IV": (st.time, st.event, st.stage.astype(int), lr_stage),
                                "high vs low risk": (d.time, d.event, np.where(high, "high", "low"), lr_grp)}.items():
    tab, stat, p = logrank_by_hand(tt, ee, gg)
    print(f"{name}:"); print(tab.to_string())
    print(f"  by hand: chi2 = {stat:.2f} on {len(tab) - 1} df, p = {p:.3g} | lifelines: chi2 = {ref.test_statistic:.2f}, p = {ref.p_value:.3g}\n")
    hand[name] = {"chi2": round(stat, 2), "df": len(tab) - 1, "p": p, "table": tab.reset_index().astype(str).to_dict(orient="records")}

# %% [markdown]
# ## C2. Does the risk score work in every subgroup? Out-of-fold C-index within stage, age and PAM50 groups
# (groups with at least 10 deaths). A score that only separates stage I from stage IV would look good pooled
# but add nothing within a stage.

# %%
pam_d = d["pam50"].fillna("unknown").values; age_d = d["age"].values; st_d = d["stage"].values
grp_def = {"Stage I-II": st_d <= 2, "Stage III-IV": st_d >= 3, "Age < 50": age_d < 50, "Age 50-64": (age_d >= 50) & (age_d < 65),
           "Age 65+": age_d >= 65, "LumA": pam_d == "LumA", "LumB": pam_d == "LumB", "Basal": pam_d == "Basal", "Her2": pam_d == "Her2"}
crow = []
for gname, m in grp_def.items():
    n, ev = int(m.sum()), int(d.event.values[m].sum())
    ci = round(float(concordance_index(d.time.values[m], -oof_risk[m], d.event.values[m])), 3) if ev >= 10 else np.nan
    crow.append((gname, n, ev, ci))
sub_c = pd.DataFrame(crow, columns=["group", "n", "deaths", "C-index"])
print(sub_c.to_string(index=False))
print("pooled out-of-fold C-index (repeat 1):", round(float(concordance_index(d.time, -oof_risk, d.event)), 3))

# %% [markdown]
# ## D. Trial size: events needed (Schoenfeld) and an enrolment simulation
# Suppose a trial enrols only the high-risk group and tests a new treatment against standard care (1:1).
# Events needed = (z_{1-a/2} + z_{1-b})^2 / (0.25 * ln(HR)^2), for 80% power and two-sided alpha = 0.05.
# Patients needed = events / probability of an event within follow-up. The enrolment numbers below are
# assumptions, not data: 30 sites, each enrolling Poisson(1.0) eligible high-risk patients a month.

# %%
z = norm.ppf(0.975) + norm.ppf(0.80)
hrs = np.linspace(0.55, 0.85, 31)
events = z**2 / (0.25 * np.log(hrs) ** 2)
p_event = 1 - s5_hi  # 5-year event probability in the high-risk group (control arm)
patients = events / p_event
for h in [0.6, 0.7, 0.8]:
    e = z**2 / (0.25 * np.log(h) ** 2)
    print(f"HR {h}: {e:.0f} events, about {e/p_event:.0f} high-risk patients with 5-year follow-up")

rng = np.random.default_rng(C.SEED)
target = int(np.ceil(z**2 / (0.25 * np.log(0.7) ** 2) / p_event))
months = []
for _ in range(5000):
    total, m = 0, 0
    while total < target:
        m += 1; total += rng.poisson(1.0, 30).sum()
    months.append(m)
months = np.array(months)
print(f"enrolling {target} patients (HR 0.7): median {np.median(months):.0f} months, 90th percentile {np.percentile(months, 90):.0f} months")

try:  # live trial landscape from ClinicalTrials.gov (API v2), as in Lab 12
    import requests
    r = requests.get("https://clinicaltrials.gov/api/v2/studies", timeout=20,
                     params={"query.cond": "breast cancer", "filter.overallStatus": "RECRUITING", "countTotal": "true", "pageSize": 1})
    n_recruiting = r.json().get("totalCount")
    print("recruiting breast cancer trials on ClinicalTrials.gov today:", n_recruiting)
    json.dump({"recruiting_breast_cancer_trials": n_recruiting, "retrieved": pd.Timestamp.today().strftime("%Y-%m-%d")},
              open("../results/ctgov_cache.json", "w"), indent=1)
except Exception as e:  # offline: fall back to the last successful query, and say so
    cache = json.load(open("../results/ctgov_cache.json")) if os.path.exists("../results/ctgov_cache.json") else {}
    n_recruiting = cache.get("recruiting_breast_cancer_trials")
    print("ClinicalTrials.gov not reached:", e.__class__.__name__, "| using the cached count", n_recruiting, "from", cache.get("retrieved"))

# %% [markdown]
# ## Figure 4

# %%
fig, ax = plt.subplots(2, 2, figsize=(12, 8.4)); ax = ax.ravel()
cols = {1: "#4C72B0", 2: "#55A868", 3: "#DD8452", 4: "#C44E52"}
for s in sorted(st.stage.unique()):
    m = st.stage == s
    KaplanMeierFitter().fit(st.time[m] / 365.25, st.event[m], label=f"Stage {['I','II','III','IV'][int(s)-1]} (n={int(m.sum())})").plot_survival_function(ax=ax[0], ci_show=False, color=cols[int(s)])
ax[0].set_xlabel("Years since diagnosis"); ax[0].set_ylabel("Overall survival"); ax[0].set_ylim(0, 1.02)
ax[0].set_title(f"A. By stage (log-rank p = {lr_stage.p_value:.1e})", fontsize=10); ax[0].legend(fontsize=8)
KaplanMeierFitter().fit(d.time[~high] / 365.25, d.event[~high], label=f"Low risk (n={int((~high).sum())})").plot_survival_function(ax=ax[1], color="#4C72B0")
KaplanMeierFitter().fit(d.time[high] / 365.25, d.event[high], label=f"High risk (n={int(high.sum())})").plot_survival_function(ax=ax[1], color="#C44E52")
ax[1].axvline(5, ls=":", color="grey"); ax[1].set_ylim(0, 1.02); ax[1].set_xlabel("Years since diagnosis")
ax[1].set_title(f"B. Out-of-fold Cox risk, clinical + RNA\nHR {hr:.2f}, log-rank p = {lr_grp.p_value:.1e}", fontsize=10); ax[1].legend(fontsize=8)
ax[2].plot(hrs, events, color="#8172B3", label="Events needed")
ax[2].plot(hrs, patients, color="#937860", ls="--", label="High-risk patients needed")
ax[2].set_yscale("log"); ax[2].set_xlabel("Hazard ratio the trial must detect"); ax[2].set_ylabel("Number (log scale)")
ax[2].set_title("C. Trial size, 80% power, alpha 0.05, 1:1", fontsize=10); ax[2].legend(fontsize=8)
s4 = sub_c.dropna(subset=["C-index"]).iloc[::-1]
ax[3].barh(s4["group"] + "  (n=" + s4["n"].astype(str) + ", " + s4["deaths"].astype(str) + ")", s4["C-index"],
           color=["#937860" if g.startswith("Stage") else "#8172B3" if g.startswith("Age") else "#55A868" for g in s4["group"]])
ax[3].axvline(0.5, ls="--", color="grey", lw=1); ax[3].axvline(concordance_index(d.time, -oof_risk, d.event), ls=":", color="#C44E52", lw=1.2)
ax[3].set_xlim(0.3, 1); ax[3].set_xlabel("C-index (dotted: all patients)"); ax[3].tick_params(axis="y", labelsize=8)
ax[3].set_title("D. Out-of-fold risk score by subgroup (n, deaths)", fontsize=10)
fig.suptitle(f"Real TCGA-BRCA overall survival, n = {len(df)} patients ({int(df.event.sum())} deaths)", fontsize=10)
fig.tight_layout(); fig.savefig("../figures/fig4_survival.png", dpi=200); plt.show()

# %%
json.dump({"n_all": len(df), "deaths_all": int(df.event.sum()), "median_followup_years": round(float(df.time.median() / 365.25), 2),
           "stage_logrank_p": float(lr_stage.p_value), "stage_5y_survival": km5,
           "cindex": {k: [round(float(np.mean(v)), 3), round(float(np.std(v)), 3)] for k, v in cidx.items()},
           "n_cox": len(d), "deaths_cox": int(d.event.sum()), "risk_group_hr": round(hr, 2), "risk_group_logrank_p": float(lr_grp.p_value),
           "five_year_survival_high_low": [round(s5_hi, 3), round(s5_lo, 3)],
           "events_needed": {str(h): int(round(z**2 / (0.25 * np.log(h) ** 2))) for h in [0.6, 0.7, 0.8]},
           "enrolment_target_hr07": target, "enrolment_months_median_p90": [float(np.median(months)), float(np.percentile(months, 90))],
           "recruiting_trials_ctgov": n_recruiting, "subgroup_cindex": sub_c.to_dict(orient="records"), "logrank_by_hand": hand},
          open("../results/survival.json", "w"), indent=1)
