"""
Research-use-only survival-risk explorer for advanced NSCLC (clinical + plasma ctDNA).

Synchronized with the manuscript model: SUCCESSFUL_CTDX_LUNG == True (N = 1,102; 606 deaths),
5 clinical covariates (AGE_CURRENT median-imputed, no age-missing indicator) + 7 ctDNA features,
ridge-penalized Cox (alpha = 1.0).  Survival time is as defined by the public OS_MONTHS field
(time from diagnosis of stage IV / recurrent NSCLC, no left truncation): NOT time from plasma draw.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st
from matplotlib.patches import Patch
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv

st.set_page_config(page_title="NSCLC ctDNA survival-risk explorer (research use only)", page_icon="ðŸ«", layout="wide")

NAVY, BLUE, CRIMSON, TEAL, COBALT, GREY = "#1B365D", "#0077B6", "#D62828", "#2A9D8F", "#0047AB", "#6B7280"
DATA_PATH = "data/processed/msk_nsclc_baseline_ctdna.csv"
GITHUB_URL = "https://github.com/Nadeem786087/ctdna-nsclc-survival"

# Values reported in the manuscript (static; NOT recomputed by the app)
MS = {"n": 1102, "events": 606, "km_median": 27.6,
      "c_clin": 0.6520, "c_int": 0.7027, "delta_rep": "+0.0513 (SD 0.0023, 10x5 CV)",
      "uno_clin": 0.635, "uno_int": 0.686, "nri": "65.0% (95% CI 52.1% to 79.3%)",
      "syd_clin": 0.658, "syd_int": 0.683, "syd_delta": "+0.025 (95% CI -0.024 to +0.074)",
      "slope12": 1.30, "slope24": 1.06}

CLIN_NUM = ["AGE", "SMOKING_BINARY", "PRIOR_TX_BINARY"]
CLIN_CAT = ["SEX", "HISTOLOGY"]
CTDNA_COLS = ["ctdna_detected", "log10_max_vaf_pos", "mut_TP53", "mut_KRAS", "mut_EGFR", "mut_STK11", "mut_KEAP1"]
PRETTY = {"AGE": "Age", "SMOKING_BINARY": "Smoking history", "PRIOR_TX_BINARY": "Prior systemic therapy",
          "ctdna_detected": "ctDNA detected", "log10_max_vaf_pos": "log10 maxVAF (shedders)",
          "mut_TP53": "TP53 variant", "mut_KRAS": "KRAS variant", "mut_EGFR": "EGFR variant",
          "mut_STK11": "STK11 variant", "mut_KEAP1": "KEAP1 variant"}


def pretty_feature(raw: str) -> str:
    name = raw.split("__", 1)[-1]
    if name in PRETTY: return PRETTY[name]
    if name.startswith("SEX_"): return f"Sex: {name[4:]}"
    if name.startswith("HISTOLOGY_"): return f"Histology: {name[10:]}"
    return name


def ordinal(n: float) -> str:
    n = int(round(n))
    suf = "th" if 10 <= n % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suf}"


st.markdown("""
<style>
.block-container {padding-top: 2.8rem; max-width: 1250px;}
h1, h2, h3 {color: #1B365D;}
.disclaimer {background:#FDF1F1; border:1px solid #F3C5C5; border-left:6px solid #D62828; border-radius:8px;
  padding:.75rem 1rem; margin:.4rem 0 1rem 0; color:#7A1616; font-size:.92rem;}
.disclaimer b {color:#D62828;}
.timebox {background:#FFF8E6; border:1px solid #F1D79A; border-left:6px solid #E0A100; border-radius:8px;
  padding:.65rem 1rem; margin-bottom:1rem; color:#5C4300; font-size:.9rem;}
.kpi {background:#fff; border:1px solid #DCE3EC; border-top:4px solid #0077B6; border-radius:10px; padding:.8rem 1rem;
  box-shadow:0 1px 3px rgba(27,54,93,.07);}
.kpi-l {font-size:.72rem; font-weight:700; color:#64748B; text-transform:uppercase; letter-spacing:.06em;}
.kpi-v {font-size:1.8rem; font-weight:800; color:#1B365D; line-height:1.25;}
.kpi-s {font-size:.82rem; font-weight:600;} .kpi-n {font-size:.72rem; color:#94A3B8;}
.card {background:#F8FAFC; border:1px solid #E2E8F0; border-radius:10px; padding:.8rem 1rem; margin:.5rem 0; color:#334155; font-size:.92rem;}
</style>""", unsafe_allow_html=True)


# --------------------------------------------------------------------------- reference model
@st.cache_resource(show_spinner="Fitting reference Cox model on the cohort...")
def train_reference_model():
    df = pd.read_csv(DATA_PATH)
    df = df[df["SUCCESSFUL_CTDX_LUNG"].astype(str).str.upper() == "TRUE"].reset_index(drop=True)   # drop failed assays
    df["AGE"] = pd.to_numeric(df["AGE_CURRENT"], errors="coerce")                                  # median-imputed in the pipeline
    df["SEX"] = df["SEX"].fillna("Unknown").astype(str)
    df["HISTOLOGY"] = df["HISTOLOGY"].fillna("Other").astype(str)
    df["SMOKING_BINARY"] = df["SMOKING_STATUS"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})
    df["PRIOR_TX_BINARY"] = df["PRIOR_TREATMENT"].map({True: 1.0, False: 0.0, "True": 1.0, "False": 0.0})
    df["log10_max_vaf_pos"] = np.where(df["ctdna_detected"] == 1, np.log10(df["max_vaf"].clip(lower=1e-4)), 0.0)

    prep = ColumnTransformer([
        ("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), CLIN_NUM + CTDNA_COLS),
        ("cat", Pipeline([("imp", SimpleImputer(strategy="most_frequent")),
                          ("ohe", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False))]), CLIN_CAT)])
    X = prep.fit_transform(df)
    ev, tm = df["OS_EVENT"].astype(bool).values, df["OS_MONTHS"].astype(float).values
    model = CoxPHSurvivalAnalysis(alpha=1.0).fit(X, Surv.from_arrays(event=ev, time=tm))

    risk = model.predict(X)
    med = float(np.median(risk))
    t_u = np.asarray(model.unique_times_, dtype=float)
    grid = np.linspace(0.0, min(60.0, float(t_u.max())), 301)
    S_all = model.predict_survival_function(X, return_array=True)
    mean_curve = lambda m: np.r_[1.0, S_all[m].mean(axis=0)][np.searchsorted(t_u, grid, side="right")]
    hi = risk >= med
    try:
        from lifelines import KaplanMeierFitter
        km_med = float(KaplanMeierFitter().fit(tm, ev).median_survival_time_)
    except Exception:
        km_med = float("nan")
    return {"prep": prep, "model": model, "median_risk": med, "cohort_risk": np.sort(risk), "t_u": t_u, "grid": grid,
            "mean_raw": S_all.mean(axis=0), "curves": {"all": mean_curve(np.ones(len(risk), bool)), "low": mean_curve(~hi), "high": mean_curve(hi)},
            "x_mean": X.mean(axis=0), "names": [pretty_feature(n) for n in prep.get_feature_names_out()],
            "n": len(df), "events": int(ev.sum()), "km_median": km_med, "age_median": float(df["AGE"].median()),
            "age_missing": int(df["AGE"].isna().sum())}


REF = train_reference_model()
prep, model, grid, curves = REF["prep"], REF["model"], REF["grid"], REF["curves"]

# --------------------------------------------------------------------------- presets
DEFAULTS = {"age": 64, "age_unknown": False, "sex": "Female", "histology": "Adenocarcinoma", "smoking": True, "prior_tx": False,
            "ctdna_pos": True, "max_vaf": 0.045, "mut_tp53": False, "mut_kras": False, "mut_egfr": False,
            "mut_stk11": False, "mut_keap1": False}
DEFAULTS.update({"smoking_unknown": False, "prior_unknown": False})
PRESETS = {
    "Case A: high-burden shedder": {**DEFAULTS, "age": 68, "sex": "Male", "histology": "Squamous Cell Carcinoma",
                                    "max_vaf": 0.142, "mut_tp53": True, "mut_keap1": True},
    "Case B: EGFR-variant, low burden": {**DEFAULTS, "age": 59, "smoking": False, "max_vaf": 0.018, "mut_egfr": True},
    "Case C: ctDNA-negative": {**DEFAULTS, "age": 62, "ctdna_pos": False, "max_vaf": 0.0},
}
CUSTOM = "Custom (manual entry)"
for k, v in DEFAULTS.items(): st.session_state.setdefault(k, v)
st.session_state.setdefault("preset", CUSTOM)


def apply_preset():
    p = st.session_state.get("preset", CUSTOM)
    if p in PRESETS: st.session_state.update(PRESETS[p])


# --------------------------------------------------------------------------- sidebar
sb = st.sidebar
sb.header("One-click case preset")
sb.selectbox("Load an example profile", [CUSTOM] + list(PRESETS), key="preset", on_change=apply_preset,
             help="Illustrative profiles for exploring the model; not real patients.")
if st.session_state.get("preset") in PRESETS and any(st.session_state.get(k) != v for k, v in PRESETS[st.session_state["preset"]].items()): sb.caption("Example modified; selector shows the last loaded preset.")
sb.header("Clinical profile")
age_unknown = sb.checkbox("Age unknown (use cohort median)", key="age_unknown",
                          help="Age is median-imputed in the training data when missing, so this matches the model.")
sb.slider("Age (years; model uses current age)", 25, 90, key="age", disabled=age_unknown)
sb.selectbox("Sex", ["Female", "Male", "Unknown"], key="sex", help="Unknown matches the training category for missing sex.")
sb.selectbox("Histology", ["Adenocarcinoma", "Squamous Cell Carcinoma", "Other"], key="histology", help="Other is a model category, not a specific subtype. Missing histology was also mapped to Other in the historical fit.")
smoking_unknown = sb.checkbox("Smoking history unknown (use cohort median)", key="smoking_unknown")
sb.checkbox("Smoking history (current/former)", key="smoking", disabled=smoking_unknown)
prior_unknown = sb.checkbox("Prior systemic treatment unknown (use cohort median)", key="prior_unknown")
sb.checkbox("Prior systemic treatment", key="prior_tx", disabled=prior_unknown)
sb.caption("Unchecked means No unless marked unknown. Unknown smoking and prior treatment are median-imputed, with no missingness indicator.")
sb.header("Plasma ctDNA (historical model)")
ctdna_pos = sb.checkbox("Retained call under historical gene mask", key="ctdna_pos")
off = not ctdna_pos
sb.number_input("Maximum VAF among retained variants (fraction 0-1)", min_value=0.0, max_value=1.0, step=0.005, format="%.4f", help="0.01 means 1%; enter a fraction, not a percentage.", key="max_vaf", disabled=off)
sb.subheader("Variant in gene")
cols = sb.columns(2)
for i, (lab, key) in enumerate([("TP53", "mut_tp53"), ("KRAS", "mut_kras"), ("EGFR", "mut_egfr"), ("STK11", "mut_stk11"), ("KEAP1", "mut_keap1")]):
    cols[i % 2].checkbox(lab, key=key, disabled=off)
if off: sb.caption("Unchecked is encoded as zero by the historical model; it does not prove an assay-negative result.")
sb.caption("Mutation count, clonal ratio and PIK3CA/MET/ERBB2 flags are not model inputs.")

# --------------------------------------------------------------------------- prediction
ss = st.session_state
vaf = float(ss["max_vaf"]) if ctdna_pos else 0.0
if ctdna_pos and vaf <= 0: st.error("Enter a positive VAF fraction for a retained call, or uncheck the call. The explorer does not score a retained call with zero VAF."); st.stop()
detected = bool(ctdna_pos and vaf > 0)
flag = lambda k: int(bool(ss[k])) if detected else 0
patient = pd.DataFrame([{
    "AGE": np.nan if ss["age_unknown"] else float(ss["age"]),
    "SMOKING_BINARY": np.nan if ss["smoking_unknown"] else (1.0 if ss["smoking"] else 0.0), "PRIOR_TX_BINARY": np.nan if ss["prior_unknown"] else (1.0 if ss["prior_tx"] else 0.0),
    "SEX": ss["sex"], "HISTOLOGY": ss["histology"],
    "ctdna_detected": int(detected), "log10_max_vaf_pos": float(np.log10(max(vaf, 1e-4))) if detected else 0.0,
    "mut_TP53": flag("mut_tp53"), "mut_KRAS": flag("mut_kras"), "mut_EGFR": flag("mut_egfr"),
    "mut_STK11": flag("mut_stk11"), "mut_KEAP1": flag("mut_keap1")}])
X_pat = prep.transform(patient)
risk = float(model.predict(X_pat)[0])
S_raw = model.predict_survival_function(X_pat, return_array=True)[0]
S_pat = np.r_[1.0, S_raw][np.searchsorted(REF["t_u"], grid, side="right")]
at = lambda curve, t: float(np.r_[1.0, curve][np.searchsorted(REF["t_u"], t, side="right")])
is_high = risk >= REF["median_risk"]
pct = float((REF["cohort_risk"] < risk).mean() * 100.0)
below = np.where((S_raw <= 0.5) & (REF["t_u"] <= grid[-1]))[0]
med_surv = float(REF["t_u"][below[0]]) if len(below) else None

# --------------------------------------------------------------------------- header
st.title("Advanced NSCLC: clinical + plasma ctDNA survival-risk explorer")
st.warning("Historical exploratory model: draw timing is unverified, gene masking is not CHIP adjudication, and absent or invalid counts were historically encoded as zero. The model and metrics have not been refit under the new safeguards. Not for clinical decisions.")
st.caption("Ridge-penalized Cox model on the public ctDx Lung cohort (MSK + Sydney). Companion to the manuscript; see the Validation tab.")
st.markdown('<div class="disclaimer"><b>Research use only: not for clinical decision-making.</b> Retrospective model with internal '
            'cross-validation only; the gain from ctDNA features was not confirmed in a small geographic hold-out; no independent external validation.</div>',
            unsafe_allow_html=True)
st.markdown(f'<div class="timebox"><b>Time origin.</b> The historical model uses OS_MONTHS from diagnosis of stage IV or recurrent NSCLC and does not use left truncation. A public cohort-entry event was used in sensitivity analyses, but it is not a verified plasma-draw date. The entry-selected cohort and unknown draw timing may bias these in-sample curves. They are not survival from the plasma draw or an individualized conditional survival calculation from entry. Out-of-fold calibration slopes were {MS["slope12"]:.2f} (12 mo) and {MS["slope24"]:.2f} (24 mo).</div>', unsafe_allow_html=True)
if (REF["n"], REF["events"]) != (MS["n"], MS["events"]) or abs(REF["km_median"] - MS["km_median"]) > 0.15:
    st.error(f"Loaded data (N={REF['n']}, deaths={REF['events']}, KM median={REF['km_median']:.1f}) differ from the manuscript cohort "
             f"(N={MS['n']}, deaths={MS['events']}, KM median={MS['km_median']}). Check the CSV before using this app.")


def kpi(label, value, sub, color, note="", top=BLUE):
    return (f'<div class="kpi" style="border-top-color:{top}"><div class="kpi-l">{label}</div>'
            f'<div class="kpi-v" style="color:{top if label == "Risk stratum" else NAVY}">{value}</div>'
            f'<div class="kpi-s" style="color:{color}">{sub}</div><div class="kpi-n">{note}</div></div>')


def landmark(m):
    p, c = at(S_raw, m), at(REF["mean_raw"], m)
    d = (p - c) * 100
    return kpi(f"{m}-month survival from diagnosis", f"{p*100:.1f}%", f"{'â–²' if d >= 0 else 'â–¼'} {d:+.1f} pts vs cohort",
               TEAL if d >= 0 else CRIMSON, f"Cohort mean {c*100:.1f}% (in-sample)")


k = st.columns(4)
tier = CRIMSON if is_high else TEAL
k[0].markdown(kpi("Risk stratum", "High" if is_high else "Low", f"{ordinal(pct)} percentile of cohort risk", tier,
                  "vs. cohort median linear predictor", top=tier), unsafe_allow_html=True)
for col, m in zip(k[1:], (6, 12, 24)): col.markdown(landmark(m), unsafe_allow_html=True)
st.write("")
st.caption("Risk stratum uses unrounded model risk relative to the cohort median; the percentile is rounded.")

tab1, tab2, tab3 = st.tabs(["Survival trajectory", "Log-hazard contributions", "Validation & methods"])

# --------------------------------------------------------------------------- tab 1
with tab1:
    col = CRIMSON if is_high else BLUE
    fig, ax = plt.subplots(figsize=(10, 5.4), dpi=150)
    ax.fill_between(grid, curves["high"], curves["low"], color=BLUE, alpha=0.08, lw=0)
    ax.plot(grid, curves["low"], "--", color=TEAL, lw=1.9, label="Cohort low-risk stratum (mean predicted)")
    ax.plot(grid, curves["high"], "--", color=CRIMSON, lw=1.9, alpha=0.85, label="Cohort high-risk stratum (mean predicted)")
    ax.plot(grid, curves["all"], ":", color=GREY, lw=1.3, label="Cohort overall (mean predicted)")
    ax.axhline(0.5, color="#94A3B8", lw=0.8, ls=":")
    ax.step(np.r_[0.0, REF["t_u"]], np.r_[1.0, S_raw], where="post", color=col, lw=3.4, label="Entered profile (predicted)", zorder=4)
    for m in (6, 12, 24):
        y = at(S_raw, m)
        ax.scatter([m], [y], s=90, color=col, edgecolor="white", linewidth=1.5, zorder=6)
        ax.annotate(f"{m} mo\n{y*100:.1f}%", (m, y), xytext=(10, 12), textcoords="offset points", fontsize=9, fontweight="bold",
                    color=NAVY, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1"), zorder=7)
    if med_surv is not None and med_surv <= 60:
        ax.axvline(med_surv, color=NAVY, lw=1.3, ls="-.", alpha=0.8)
        ax.text(med_surv + 0.4, 0.97, f"Est. median\n{med_surv:.1f} mo", fontsize=9, color=NAVY, fontweight="bold", va="top")
    ax.set_xlim(0, 60); ax.set_ylim(0, 1.05)
    ax.set_xlabel("Months from diagnosis (OS_MONTHS; not from plasma draw)", fontsize=11, color=NAVY)
    ax.set_ylabel("Predicted overall survival probability", fontsize=11, color=NAVY)
    ax.set_title("Predicted survival vs cohort reference strata (in-sample)", fontsize=13, fontweight="bold", color=NAVY, loc="left")
    ax.legend(loc="lower left", fontsize=9, framealpha=0.95); ax.grid(alpha=0.25)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.tight_layout(); st.pyplot(fig); plt.close(fig)
    mt = "not reached within 60 months" if med_surv is None else f"about {med_surv:.1f} months"
    st.markdown(f'<div class="card">Estimated median survival from diagnosis for this profile: <b>{mt}</b>. Cohort Kaplan-Meier median OS: '
                f'<b>{REF["km_median"]:.1f} months</b>. Reference strata are mean predicted curves of cohort patients below / at-or-above the median '
                f'model risk.</div>', unsafe_allow_html=True)
    st.caption("The entered profile uses the fitted step function. Reference mean curves are sampled on a grid and connected for display.")
# --------------------------------------------------------------------------- tab 2
with tab2:
    coefs = np.asarray(model.coef_, float)
    phi = coefs * (X_pat[0] - REF["x_mean"])
    names, total = REF["names"], float(phi.sum())
    order = np.argsort(np.abs(phi))
    vals, labs = phi[order], [names[i] for i in order]
    coded = {"ctDNA detected": int(detected), "TP53 variant": flag("mut_tp53"), "KRAS variant": flag("mut_kras"), "EGFR variant": flag("mut_egfr"), "STK11 variant": flag("mut_stk11"), "KEAP1 variant": flag("mut_keap1"), "Smoking history": "imputed" if ss["smoking_unknown"] else int(ss["smoking"]), "Prior systemic therapy": "imputed" if ss["prior_unknown"] else int(ss["prior_tx"])}
    labs = [f"{n} [coded {coded[n]}]" if n in coded else f"{n} [coded {int(n[5:] == ss['sex'])}]" if n.startswith("Sex: ") else f"{n} [coded {int(n[11:] == ss['histology'])}]" if n.startswith("Histology: ") else n for n in labs]
    fig2, ax2 = plt.subplots(figsize=(10, 0.42 * len(vals) + 2.0), dpi=150)
    bars = ax2.barh(labs, vals, color=[CRIMSON if v > 0 else COBALT for v in vals], height=0.68, edgecolor="white")
    ax2.axvline(0, color=NAVY, lw=1.1)
    span = max(float(np.abs(vals).max()), 1e-6)
    for b, v in zip(bars, vals):
        ax2.text(v + (0.015 if v >= 0 else -0.015) * span, b.get_y() + b.get_height() / 2, f"{v:+.3f}", va="center",
                 ha="left" if v >= 0 else "right", fontsize=8.5, fontweight="bold", color=NAVY)
    ax2.set_xlim(-span * 1.3, span * 1.3)
    ax2.set_xlabel("Contribution to log-hazard relative to the cohort mean (beta x (x - mean))", fontsize=10, color=NAVY)
    ax2.set_title("Patient-specific log-hazard contributions", fontsize=13, fontweight="bold", color=NAVY, loc="left")
    ax2.legend(handles=[Patch(color=CRIMSON, label="Raises predicted mortality risk"), Patch(color=COBALT, label="Lowers predicted mortality risk")],
               loc="lower right", fontsize=9)
    for s in ("top", "right"): ax2.spines[s].set_visible(False)
    fig2.tight_layout(); st.pyplot(fig2); plt.close(fig2)
    st.markdown(f'<div class="card">Net log-hazard shift vs the average cohort profile: <b>{total:+.3f}</b> (hazard ratio <b>{np.exp(total):.2f}</b>). '
                'Values are exact for a linear predictor on the standardized design matrix of the ridge-penalized model. Several ctDNA features are correlated '
                '(detection, VAF, gene flags), so individual bars should be read as model contributions, not independent causal effects.</div>',
                unsafe_allow_html=True)
    st.caption("Labels show model coding before centering: 1 = selected/yes, 0 = not selected/no, and imputed = unknown. A coded 0 can have a nonzero bar because contributions are centered on cohort means. A gene coded 0 is scored as zero; it does not necessarily mean it tested negative.")
    with st.expander("Full coefficient table"):
        tab = pd.DataFrame({"Feature": names, "Ridge-Cox coefficient (per SD / indicator)": np.round(coefs, 4), "Contribution (log-hazard)": np.round(phi, 4)})
        st.dataframe(tab.sort_values("Contribution (log-hazard)", key=np.abs, ascending=False).reset_index(drop=True), width="stretch", hide_index=True)

# --------------------------------------------------------------------------- tab 3
with tab3:
    st.subheader("Cohort (computed live from the CSV)")
    c = st.columns(4)
    c[0].metric("Patients", f"{REF['n']:,}"); c[1].metric("Deaths", f"{REF['events']:,}")
    c[2].metric("Kaplan-Meier median OS", f"{REF['km_median']:.1f} mo"); c[3].metric("Age missing (median-imputed)", f"{REF['age_missing']:,}")
    st.subheader("Performance reported in the manuscript (static values)")
    perf = pd.DataFrame({
        "Evaluation": ["5-fold CV C-index (seed 42)", "Uno C-index, 36 months (pooled out-of-fold)", "Paired C-index difference, repeated 10x5 CV",
                       "12-month KM-based continuous NRI", "MSK-trained, Sydney-tested C-index (n=125, 99 deaths)"],
        "Clinical baseline": [f"{MS['c_clin']:.4f}", f"{MS['uno_clin']:.3f}", "-", "-", f"{MS['syd_clin']:.3f}"],
        "Integrated clinical + ctDNA": [f"{MS['c_int']:.4f}", f"{MS['uno_int']:.3f}", MS["delta_rep"], MS["nri"], f"{MS['syd_int']:.3f}"]})
    st.table(perf)
    st.markdown(f'<div class="card"><b>Geographic hold-out.</b> Paired difference in Sydney: {MS["syd_delta"]}; the interval includes zero, so the internal gain was '
                'not confirmed externally. Age is missing for all Sydney patients.</div>', unsafe_allow_html=True)
    st.subheader("Model")
    st.markdown("""
- **Cohort:** public cBioPortal release (`nsclc_ctdx_msk_2022`), selected ctDx Lung plasma sample with unverified timing, `SUCCESSFUL_CTDX_LUNG == True`.
- **Clinical inputs:** age (`AGE_CURRENT`, median-imputed when missing; no missing indicator), sex, histology, smoking history, prior systemic treatment.
- **ctDNA inputs (7):** detection, log10 maxVAF in shedders (0 otherwise), and variant flags for TP53, KRAS, EGFR, STK11, KEAP1, after removing 14 CH-associated genes.
- **Model:** ridge-penalized Cox (`CoxPHSurvivalAnalysis`, alpha = 1.0); standardized numerics, one-hot categoricals; fit once on the full cohort for this display.
- **Risk stratum:** high if the linear predictor is at or above the cohort median; percentile is the rank within the cohort.
""")
    st.markdown("**Limitations.** The historical model uses diagnosis-origin time without left truncation and unverified plasma timing. Without matched white-blood-cell sequencing, clonal-hematopoiesis variants in retained genes such as TP53 cannot be adjudicated. Treatment after sampling is not modeled. There is no independent external validation. The prior-treatment association may reflect selection, timing, or confounding; it does not establish a treatment effect.")
    st.markdown(f"**Code and manuscript materials:** [{GITHUB_URL}]({GITHUB_URL})")

st.markdown('<div style="text-align:center;color:#94A3B8;font-size:.78rem;margin-top:1.2rem">Research use only. Not a medical device.</div>',
            unsafe_allow_html=True)

