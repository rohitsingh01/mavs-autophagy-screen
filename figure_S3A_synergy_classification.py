"""
Figure S3A — Synergy score heatmap + responder/non-responder classification
=============================================================================

Reproduces:
  - Figure 3B: Responder (R) / Non-responder (NR) classification of 52 cell lines
              based on poly(dA:dT) Response Area (AUC).
  - Figure S3A: Synergy score heatmap for SAR405 + poly(dA:dT) across cell lines.

Pipeline:
  Stage 1: Median-cutoff classification of baseline sensitivity to poly(dA:dT)
           using Response Area (AUC) -> Responder (R) vs Non-responder (NR).
  Stage 2: Compute SAR405 + poly(dA:dT) synergy score per cell line (Loewe model,
           values supplied by Revvity HTRF report).
  Stage 3: Final 4-stage classification:
             Stage 1 (Intrinsic NR):           NR + synergy <= 0
             Stage 2 (Monotherapy R):           R  + synergy <= 0
             Stage 3 (Synergy-Converted R):     NR + synergy >  0
             Stage 4 (Synergy-Enhanced R):      R  + synergy >  0
           For downstream analyses:
             Responders     = Stage 3 + Stage 4
             Non-responders = Stage 1
             (Stage 2 excluded to enrich for autophagy-dependent effects)

Inputs:
  BYU_20675_Final_Data_Tables.xlsx
    - Sheet "Single Agent HTRF metrics"
        columns: Cell Line, Tissue, Agent, EC50 (uM), Max Dose Present (uM),
                 Max Response Observed (pg/mL), Response Area
    - Sheet "Combination HTRF Metrics"
        columns: Cell Line, Tissue, Combination, Synergy Score, Loewe Volume

Outputs:
  classifications.csv                -- cell line -> Stage, R/NR label (all stages)
  synergy_scores_ranked.csv          -- cell lines used in Figure S3A (Stages 1/3/4)
  Figure_S3A_synergy_heatmap.png/.pdf
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
EXCEL_PATH       = "/Users/rohitsingh/PyCharmMiscProject/BYU_20675_Final_Data_Tables (2) (1).xlsx"
SINGLE_SHEET     = "Single Agent HTRF metrics"
COMBO_SHEET      = "Combination HTRF Metrics"

SINGLE_AGENT_COL = "Agent"
SINGLE_AGENT     = "Poly-dA:dT"

COMBO_COL        = "Combination"
COMBO_NAME       = "SAR405 x Poly-dA:dT"

RESPONSE_COL     = "Response Area"
SYNERGY_COL      = "Synergy Score"

# Colorbar cap for Figure S3A. The manuscript figure caps at ~4 so the bulk
# of the cell lines are visible. MDST8 is a genuine outlier (~330) and will
# saturate at the top of the scale, same as in the published figure.
VMAX_HEATMAP     = 4

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def normalize(name):
    """Normalize cell line names to handle spacing/hyphen/case differences."""
    if pd.isna(name):
        return "UNKNOWN"
    return str(name).upper().replace(" ", "").replace("-", "")

# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------
single_df = pd.read_excel(EXCEL_PATH, sheet_name=SINGLE_SHEET)
combo_df  = pd.read_excel(EXCEL_PATH, sheet_name=COMBO_SHEET)
single_df.columns = single_df.columns.str.strip()
combo_df.columns  = combo_df.columns.str.strip()

# Filter to the relevant single-agent and combination
single_pdt = single_df[single_df[SINGLE_AGENT_COL] == SINGLE_AGENT].copy()
combo_use  = combo_df[combo_df[COMBO_COL] == COMBO_NAME].copy()

# Some cell lines may appear multiple times in the single-agent sheet
# (different max doses). Keep one row per cell line: the one with the highest
# Max Dose Present, which represents the full dose-response curve.
dose_col = None
for candidate in ["Max Dose Present (uM)", "Max Dose Present (\u00b5M)", "Max Dose Present (µM)"]:
    if candidate in single_pdt.columns:
        dose_col = candidate
        break

if dose_col is not None:
    single_pdt = (
        single_pdt.sort_values(dose_col, ascending=False)
                  .drop_duplicates(subset=["Cell Line"], keep="first")
    )

single_pdt["CL_norm"] = single_pdt["Cell Line"].apply(normalize)
combo_use["CL_norm"]  = combo_use["Cell Line"].apply(normalize)

# ---------------------------------------------------------------------------
# Stage 1: AUC-based baseline classification (median cutoff)
# ---------------------------------------------------------------------------
auc = single_pdt[["Cell Line", "CL_norm", RESPONSE_COL]].dropna(subset=[RESPONSE_COL])
median_cut = auc[RESPONSE_COL].median()
print(f"[Stage 1] N cell lines with valid Response Area: {len(auc)}")
print(f"[Stage 1] Median Response Area cutoff: {median_cut:.3f}")

auc["Baseline"] = np.where(auc[RESPONSE_COL] >= median_cut, "R", "NR")
baseline_map = dict(zip(auc["CL_norm"], auc["Baseline"]))

# ---------------------------------------------------------------------------
# Stage 2: 4-stage synergy classification
# ---------------------------------------------------------------------------
records = []
for _, row in combo_use.iterrows():
    cl_orig = row["Cell Line"]
    cl_norm = row["CL_norm"]
    syn     = row[SYNERGY_COL]
    base    = baseline_map.get(cl_norm)

    if base is None or pd.isna(syn):
        continue

    if base == "NR" and syn <= 0:
        stage = "Stage 1: Intrinsic NR"
        group = "NR"
    elif base == "R" and syn <= 0:
        stage = "Stage 2: Monotherapy R"
        group = "EXCLUDE"
    elif base == "NR" and syn > 0:
        stage = "Stage 3: Synergy-Converted R"
        group = "R"
    else:  # base == "R" and syn > 0
        stage = "Stage 4: Synergy-Enhanced R"
        group = "R"

    records.append({
        "Cell Line": cl_orig,
        "CL_norm":   cl_norm,
        "Baseline":  base,
        "Synergy Score": syn,
        "Stage":     stage,
        "Group":     group,
    })

class_df = pd.DataFrame(records).sort_values("Synergy Score", ascending=False)
class_df.to_csv("classifications.csv", index=False)

print("\n[Stage classification summary]")
print(class_df["Stage"].value_counts())
print("\n[Group counts for downstream analysis]")
print(class_df["Group"].value_counts())

# ---------------------------------------------------------------------------
# Figure S3A: Synergy heatmap
# Only plot the cell lines used in downstream analysis (Stages 1, 3, 4).
# Stage 2 (Monotherapy R, baseline R + synergy <= 0) is excluded.
# ---------------------------------------------------------------------------
plot_df = class_df[class_df["Group"].isin(["R", "NR"])].copy()
plot_df = plot_df.sort_values("Synergy Score", ascending=False).reset_index(drop=True)
plot_df.to_csv("synergy_scores_ranked.csv", index=False)

print("\n[Synergy score distribution for cell lines in heatmap]")
print(plot_df["Synergy Score"].describe())

fig, ax = plt.subplots(figsize=(2.5, max(8, 0.18 * len(plot_df))))
sns.heatmap(
    plot_df[["Synergy Score"]].values,
    yticklabels=plot_df["Cell Line"].values,
    xticklabels=["Synergy Score"],
    cmap="Purples",
    vmin=0,
    vmax=VMAX_HEATMAP,
    cbar_kws={"label": "Synergy Score", "shrink": 0.5, "extend": "max"},
    ax=ax,
)
ax.tick_params(axis="y", labelsize=6)
ax.set_title("SAR405 + poly(dA:dT)\nSynergy", fontsize=10)
plt.tight_layout()
plt.savefig("Figure_S3A_synergy_heatmap.png", dpi=300, bbox_inches="tight")
plt.savefig("Figure_S3A_synergy_heatmap.pdf",         bbox_inches="tight")
plt.close()

print("\nSaved:")
print("  classifications.csv")
print("  synergy_scores_ranked.csv")
print("  Figure_S3A_synergy_heatmap.{png,pdf}")