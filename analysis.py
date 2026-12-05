"""Descriptive Malaysia-versus-world EDA for KIE4033 Assignment 1.

Run: python analysis.py. All paths are relative to this project.
The raw CSV is preserved. This script calculates descriptive results only.
"""

# %% 1. Set up reproducible paths, packages and the raw input
from pathlib import Path
import hashlib
import json
import platform
import random
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

SEED = 4033
random.seed(SEED)
np.random.seed(SEED)  # All current calculations and plots use the full data.
ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
RAW = ROOT / "data/raw/global_bleaching_environmental.csv"
PROCESSED = ROOT / "data/processed"
TABLES = ROOT / "outputs/tables"
FIGURES = ROOT / "outputs/figures"
for folder in [PROCESSED, TABLES, FIGURES]:
    folder.mkdir(parents=True, exist_ok=True)

raw = pd.read_csv(RAW, na_values=["nd"], low_memory=False)
data = raw.copy()
NUMERIC = ["Percent_Bleaching", "SSTA_DHW", "TSA_DHW", "SSTA", "Turbidity",
           "Depth_m", "Distance_to_Shore", "Cyclone_Frequency"]
PREDICTORS = ["SSTA_DHW", "Turbidity"]
ATTRIBUTES = ["Site_ID", "Date", "Date_Year", "Latitude_Degrees", "Longitude_Degrees",
              "Data_Source", "Country_Name", "Ocean_Name", "Exposure"] + NUMERIC[1:]
print(f"Raw input: {len(raw):,} rows and {len(raw.columns)} columns.")

# %% 2. Check dates, numeric ranges, identifiers and missingness
pd.DataFrame({"missing_rows": data.isna().sum(), "missing_percent": data.isna().mean()*100}).to_csv(
    TABLES / "raw_missingness.csv", index_label="variable")
dates = pd.to_datetime(data.Date, errors="coerce")
assert dates.notna().all()
assert dates.dt.year.eq(data.Date_Year).all()
assert dates.dt.month.eq(data.Date_Month).all()
assert dates.dt.day.eq(data.Date_Day).all()
assert data.Site_ID.notna().all() and data.Sample_ID.notna().all()
assert data.Latitude_Degrees.between(-90, 90).all()
assert data.Longitude_Degrees.between(-180, 180).all()
for column in NUMERIC:
    converted = pd.to_numeric(data[column], errors="coerce")
    assert not (data[column].notna() & converted.isna()).any(), f"Unexpected text: {column}"
    data[column] = converted
invalid = data.Percent_Bleaching.notna() & ~data.Percent_Bleaching.between(0, 100)
data.loc[invalid].to_csv(TABLES / "invalid_outcome_rows.csv", index=False)
data.loc[invalid, "Percent_Bleaching"] = np.nan
for column in ["SSTA_DHW", "TSA_DHW", "Turbidity", "Depth_m", "Distance_to_Shore", "Cyclone_Frequency"]:
    assert data[column].dropna().ge(0).all()

# %% 3. Collapse joined repetitions and export shared cleaned samples
attribute_counts = data.groupby("Sample_ID")[ATTRIBUTES].nunique(dropna=False)
assert not attribute_counts.gt(1).any().any(), "Resolve within-sample attributes first."
outcome_counts = data.groupby("Sample_ID").Percent_Bleaching.nunique()
conflict_ids = outcome_counts[outcome_counts.gt(1)].index
data.loc[data.Sample_ID.isin(conflict_ids)].to_csv(TABLES / "conflicting_sample_rows.csv", index=False)
samples = data.groupby("Sample_ID", as_index=False)[ATTRIBUTES + ["Percent_Bleaching"]].first()
samples["raw_rows_per_sample"] = samples.Sample_ID.map(data.groupby("Sample_ID").size())
samples["bleaching_value_count"] = samples.Sample_ID.map(outcome_counts)
samples["conflicting_bleaching"] = samples.Sample_ID.isin(conflict_ids)
samples.loc[samples.conflicting_bleaching, "Percent_Bleaching"] = np.nan
# Flagged records are exported after assigning geographical groups.
analysis = samples.loc[samples.Percent_Bleaching.notna() & ~samples.conflicting_bleaching].copy()
assert analysis.Sample_ID.is_unique
assert analysis.Percent_Bleaching.between(0, 100).all()
assert not analysis.groupby("Site_ID").Country_Name.nunique(dropna=False).gt(1).any()

def cleaning_row(country=None):
    """Count sample exclusions separately from raw CSV rows."""
    r = data if country is None else data.loc[data.Country_Name.eq(country)]
    s = samples if country is None else samples.loc[samples.Country_Name.eq(country)]
    a = analysis if country is None else analysis.loc[analysis.Country_Name.eq(country)]
    return {"scope": "Global" if country is None else country, "raw_rows": len(r),
            "raw_samples": len(s), "missing_outcome_samples": int(s.bleaching_value_count.eq(0).sum()),
            "conflicting_samples": int(s.conflicting_bleaching.sum()), "retained_samples": len(a),
            "retained_sites": int(a.Site_ID.nunique())}

cleaning = pd.DataFrame([cleaning_row(), cleaning_row("Malaysia")])
cleaning.to_csv(TABLES / "cleaning_flow.csv", index=False)
print(cleaning.to_string(index=False))

# %% 4. Assign three exclusive geographical groups and separate sensitivity views
SEA_COUNTRIES = ["Brunei", "Cambodia", "East Timor", "Timor-Leste", "Indonesia", "Laos",
                 "Lao PDR", "Malaysia", "Myanmar", "Philippines", "Singapore", "Thailand",
                 "Vietnam", "Viet Nam"]
MALAYSIA = "Malaysia"
OTHER_SEA = "Other Southeast Asia"
WORLD_EXCLUDING_SEA = "Rest of world excluding Southeast Asia"
REST_WORLD = "Rest of world (all non-Malaysian locations)"
MAIN_GROUPS = [MALAYSIA, OTHER_SEA, WORLD_EXCLUDING_SEA]

def exclusive_labels(frame):
    labels = pd.Series(pd.NA, index=frame.index, dtype="string")
    labels.loc[frame.Country_Name.eq("Malaysia").fillna(False)] = MALAYSIA
    labels.loc[frame.Country_Name.notna() & frame.Country_Name.ne("Malaysia") & frame.Country_Name.isin(SEA_COUNTRIES)] = OTHER_SEA
    labels.loc[frame.Country_Name.notna() & ~frame.Country_Name.isin(SEA_COUNTRIES)] = WORLD_EXCLUDING_SEA
    return labels

analysis["exclusive_group"] = exclusive_labels(analysis)
assert analysis.exclusive_group.notna().all(), "Review retained records without a known country."
samples["exclusive_group"] = exclusive_labels(samples)
samples.to_csv(TABLES / "samples_with_flags.csv", index=False)
malaysia = analysis.loc[analysis.exclusive_group.eq(MALAYSIA)].copy()
rest_world = analysis.loc[analysis.Country_Name.ne("Malaysia")].copy()
malaysia_reef_check = malaysia.loc[malaysia.Data_Source.eq("Reef_Check")].copy()
WINDOW_START = int(malaysia_reef_check.Date_Year.min())
WINDOW_END = int(malaysia_reef_check.Date_Year.max())
REEF_CHECK_COMPARATOR = f"Reef_Check {WINDOW_START}-{WINDOW_END} (non-Malaysian)"
analysis["in_reef_check_window"] = analysis.Data_Source.eq("Reef_Check") & analysis.Date_Year.between(WINDOW_START, WINDOW_END)
analysis["in_non_malaysian_reef_check_window"] = analysis.in_reef_check_window & analysis.Country_Name.ne("Malaysia")
groups = {name: analysis.loc[analysis.exclusive_group.eq(name)].copy() for name in MAIN_GROUPS}
groups[REST_WORLD] = analysis.loc[analysis.Country_Name.ne("Malaysia")].copy()
groups[REEF_CHECK_COMPARATOR] = analysis.loc[analysis.in_non_malaysian_reef_check_window].copy()
sample_memberships = {name: set(frame.Sample_ID) for name, frame in groups.items()}
analysis["comparison_groups"] = analysis.Sample_ID.map(lambda sample: " | ".join(
    name for name, members in sample_memberships.items() if sample in members))
analysis.to_csv(PROCESSED / "bleaching_samples.csv", index=False)
malaysia = analysis.loc[analysis.exclusive_group.eq(MALAYSIA)].copy()
malaysia.to_csv(PROCESSED / "malaysia_samples.csv", index=False)
assert sum(len(groups[g]) for g in MAIN_GROUPS) == len(analysis)
assert sum(groups[g].Site_ID.nunique() for g in MAIN_GROUPS) == analysis.Site_ID.nunique()
assert not analysis.groupby("Site_ID").exclusive_group.nunique().gt(1).any()

# %% 5. Export site outcomes and pair-aligned site environmental summaries
def site_means(frame):
    result = frame.groupby("Site_ID").agg(
        Country_Name=("Country_Name", "first"), exclusive_group=("exclusive_group", "first"),
        n_samples=("Sample_ID", "size"), n_dates=("Date", "nunique"),
        first_year=("Date_Year", "min"), last_year=("Date_Year", "max"),
        Percent_Bleaching_mean=("Percent_Bleaching", "mean"))
    result["has_repeated_samples"] = result.n_samples.gt(1)
    return result.reset_index()

def paired_site_means(frame, predictor):
    # Both means use the exact same complete survey pairs within a site.
    pair = frame[["Site_ID", "exclusive_group", "Percent_Bleaching", predictor]].dropna()
    return pair.groupby("Site_ID").agg(exclusive_group=("exclusive_group", "first"),
        n_complete_samples=("Percent_Bleaching", "size"),
        mean_bleaching_on_same_samples=("Percent_Bleaching", "mean"),
        mean_predictor=(predictor, "mean")).reset_index()

site_groups, association_parts = {}, []
for label, frame in groups.items():
    table = site_means(frame)
    table.insert(0, "group_label", label)
    site_groups[label] = table
    for predictor in PREDICTORS:
        pair = paired_site_means(frame, predictor)
        pair.insert(0, "group_label", label)
        pair.insert(1, "predictor", predictor)
        association_parts.append(pair)
site_long = pd.concat(site_groups.values(), ignore_index=True)
associations = pd.concat(association_parts, ignore_index=True)
assert not site_long.duplicated(["group_label", "Site_ID"]).any()
assert not associations.duplicated(["group_label", "predictor", "Site_ID"]).any()
site_long.to_csv(PROCESSED / "site_group_comparisons.csv", index=False)
associations.to_csv(PROCESSED / "bleaching_site_associations.csv", index=False)

sites = site_means(analysis)
membership_sets = {label: set(frame.Site_ID) for label, frame in groups.items()}
sites["comparison_groups"] = sites.Site_ID.map(lambda site: " | ".join(
    label for label, members in membership_sets.items() if site in members))
restricted = analysis.loc[analysis.in_reef_check_window]
restricted_sites = site_means(restricted)[["Site_ID", "n_samples", "Percent_Bleaching_mean"]].rename(columns={
    "n_samples": "reef_check_window_n_samples", "Percent_Bleaching_mean": "reef_check_window_bleaching_mean"})
sites = sites.merge(restricted_sites, on="Site_ID", how="left", validate="one_to_one")
sites["reef_check_window_n_samples"] = sites.reef_check_window_n_samples.fillna(0).astype(int)
for prefix, frame in [("full", analysis), ("reef_check_window", restricted)]:
    for predictor in PREDICTORS:
        pair = paired_site_means(frame, predictor).drop(columns="exclusive_group").rename(columns={
            "n_complete_samples": f"{prefix}_{predictor}_n_complete",
            "mean_bleaching_on_same_samples": f"{prefix}_{predictor}_paired_bleaching_mean",
            "mean_predictor": f"{prefix}_{predictor}_mean"})
        sites = sites.merge(pair, on="Site_ID", how="left", validate="one_to_one")
assert sites.Site_ID.is_unique
sites.to_csv(PROCESSED / "bleaching_sites.csv", index=False)

# %% 6. Compute all comparison and side-by-side summary statistics
def rank_correlation(x, y):
    pair = pd.DataFrame({"x": x, "y": y}).dropna()
    if len(pair) < 2 or pair.x.nunique() < 2 or pair.y.nunique() < 2:
        return np.nan, len(pair)
    return pair.rank(method="average").corr().loc["x", "y"], len(pair)

def describe_group(frame, label):
    result = []
    site = site_means(frame)
    for unit in ["sample", "site"]:
        values = frame.Percent_Bleaching if unit == "sample" else site.Percent_Bleaching_mean
        row = {"group_label": label, "unit": unit, "n_samples": len(frame), "n_sites": len(site),
            "n_sites_repeated": int(site.has_repeated_samples.sum()), "n_units": len(values),
            "mean_bleaching": values.mean(), "median_bleaching": values.median(),
            "zero_percent": 100*values.eq(0).mean(), "first_year": int(frame.Date_Year.min()),
            "last_year": int(frame.Date_Year.max())}
        for predictor in PREDICTORS:
            if unit == "sample":
                rho, count = rank_correlation(frame.Percent_Bleaching, frame[predictor])
            else:
                pair = paired_site_means(frame, predictor)
                rho, count = rank_correlation(pair.mean_bleaching_on_same_samples, pair.mean_predictor)
            row[f"rho_{predictor}"] = rho
            row[f"n_pairs_{predictor}"] = count
        result.append(row)
    return result

comparison = pd.DataFrame([row for label, frame in groups.items() for row in describe_group(frame, label)])
comparison.to_csv(TABLES / "comparison_summary.csv", index=False)
source_sensitivity = pd.DataFrame(describe_group(malaysia_reef_check, "Malaysia"))
source_sensitivity["source_restriction"] = "Reef_Check"
source_sensitivity["window_start"] = WINDOW_START
source_sensitivity["window_end"] = WINDOW_END
source_sensitivity.to_csv(TABLES / "malaysian_source_sensitivity.csv", index=False)

SUMMARY_VARIABLES = ["Percent_Bleaching", "SSTA_DHW", "Turbidity", "Depth_m", "Distance_to_Shore"]
summary_rows = []
for label, frame in [(MALAYSIA, malaysia), (REST_WORLD, rest_world)]:
    for variable in SUMMARY_VARIABLES:
        values = frame[variable]
        summary_rows.append({"group_label": label, "variable": variable, "n": int(values.count()),
            "mean": values.mean(), "sd": values.std(), "median": values.median(),
            "q1": values.quantile(.25), "q3": values.quantile(.75), "missing": int(values.isna().sum())})
pd.DataFrame(summary_rows).to_csv(TABLES / "malaysia_rest_world_summary.csv", index=False)
print(comparison.to_string(index=False))

# %% 7. Bleaching bands, Malaysian exposure and source/year coverage
BAND_LABELS = ["0%", ">0-10%", ">10-50%", ">50%"]
band_rows = []
for label in MAIN_GROUPS:
    for unit in ["sample", "site"]:
        values = groups[label].Percent_Bleaching if unit == "sample" else site_groups[label].Percent_Bleaching_mean
        counts = [values.eq(0).sum(), (values.gt(0)&values.le(10)).sum(),
                  (values.gt(10)&values.le(50)).sum(), values.gt(50).sum()]
        assert sum(counts) == len(values)
        for band, count in zip(BAND_LABELS, counts):
            band_rows.append({"exclusive_group": label, "unit": unit, "band": band,
                              "n": int(count), "percent": 100*count/len(values)})
band_table = pd.DataFrame(band_rows)
band_table.to_csv(TABLES / "bleaching_bands.csv", index=False)
analysis["source_category"] = np.where(analysis.Data_Source.eq("Reef_Check"), "Reef_Check",
    np.where(analysis.Data_Source.eq("Donner"), "Donner", "Other"))
source_counts = pd.crosstab(analysis.exclusive_group, analysis.source_category).reindex(
    index=MAIN_GROUPS, columns=["Reef_Check", "Donner", "Other"], fill_value=0)
source_counts.to_csv(TABLES / "source_composition_counts.csv")
source_counts.div(source_counts.sum(axis=1), axis=0).mul(100).to_csv(TABLES / "source_composition_percent.csv")
year_counts = pd.crosstab(analysis.exclusive_group, analysis.Date_Year).reindex(index=MAIN_GROUPS,
    columns=range(int(analysis.Date_Year.min()), int(analysis.Date_Year.max())+1), fill_value=0)
year_counts.to_csv(TABLES / "year_coverage_counts.csv")
exposure = malaysia.groupby("Exposure").agg(n_samples=("Sample_ID","size"), n_sites=("Site_ID","nunique"),
    median_bleaching=("Percent_Bleaching","median"), mean_bleaching=("Percent_Bleaching","mean"),
    zero_percent=("Percent_Bleaching",lambda x:100*x.eq(0).mean()))
exposure.to_csv(TABLES / "malaysia_exposure_summary.csv")
malaysia_source = malaysia.groupby("Data_Source").agg(n_samples=("Sample_ID","size"),
    mean_bleaching=("Percent_Bleaching","mean"))
malaysia_source["percent"] = 100*malaysia_source.n_samples/len(malaysia)
malaysia_source.to_csv(TABLES / "malaysia_source_summary.csv")
sea = groups[OTHER_SEA].groupby("Country_Name").agg(n_samples=("Sample_ID","size"),n_sites=("Site_ID","nunique"),
    first_year=("Date_Year","min"),last_year=("Date_Year","max"))
sea["n_sites_repeated"] = groups[OTHER_SEA].groupby(["Country_Name","Site_ID"]).size().gt(1).groupby(level=0).sum()
sea.to_csv(TABLES / "southeast_asia_country_counts.csv")
assert sea.n_samples.sum() == len(groups[OTHER_SEA])
assert source_counts.sum().sum() == len(analysis)

# %% 8. ECDFs and stacked bleaching-band bars for the exclusive groups
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                    "axes.spines.right":False,"axes.titleweight":"bold"})
COLORS = {MALAYSIA:"#157f78",OTHER_SEA:"#834f9b",WORLD_EXCLUDING_SEA:"#245585"}
WRAPPED = {MALAYSIA:"Malaysia", OTHER_SEA:"Other Southeast Asia",
           WORLD_EXCLUDING_SEA:"Rest of world excluding\nSoutheast Asia"}

def save(figure, name):
    figure.savefig(FIGURES/name, dpi=210, bbox_inches="tight")
    plt.close(figure)

def ecdf(axis, values, label):
    values=np.sort(pd.Series(values).dropna().to_numpy())
    axis.step(np.r_[0,values],np.r_[0,np.arange(1,len(values)+1)/len(values)],where="post",
              label=f"{label} (n={len(values):,})",color=COLORS[label])

fig,axes=plt.subplots(1,2,figsize=(9.0,3.0),layout="constrained")
for ax,unit in zip(axes,["sample","site"]):
    for label in MAIN_GROUPS:
        values=groups[label].Percent_Bleaching if unit=="sample" else site_groups[label].Percent_Bleaching_mean
        ecdf(ax,values,label)
    ax.set(title="Samples" if unit=="sample" else "Site means",xlabel="Bleaching (%)",ylabel="Proportion at or below x",xlim=(0,100),ylim=(0,1.02))
    ax.yaxis.set_major_formatter(PercentFormatter(1)); ax.legend(frameon=False,fontsize=8.0,loc="lower right")
save(fig,"01_exclusive_ecdf.png")

fig,ax=plt.subplots(figsize=(9.0,2.25),layout="constrained")
left=np.zeros(len(MAIN_GROUPS)); palette=["#157f78","#82b7a6","#e6b15a","#bc592e"]
for band,color in zip(BAND_LABELS,palette):
    values=band_table.loc[band_table.unit.eq("sample")&band_table.band.eq(band)].set_index("exclusive_group").loc[MAIN_GROUPS,"percent"].to_numpy()
    ax.barh(range(len(MAIN_GROUPS)),values,left=left,label=band,color=color)
    for i,(value,start) in enumerate(zip(values,left)):
        if value>=6: ax.text(start+value/2,i,f"{value:.1f}%",ha="center",va="center",fontsize=8,color="white" if band in ["0%",">50%"] else "black")
    left+=values
ax.set_yticks(range(len(MAIN_GROUPS)),[WRAPPED[g] for g in MAIN_GROUPS]); ax.invert_yaxis()
ax.set(xlabel="Share of samples (%)",xlim=(0,100)); ax.legend(ncol=4,frameon=False,loc="upper center",bbox_to_anchor=(.5,1.28),fontsize=8)
save(fig,"02_bleaching_bands.png")

# %% 9. Show source composition and observed year coverage
fig,axes=plt.subplots(1,2,figsize=(9.0,2.6),layout="constrained")
source_percent=source_counts.div(source_counts.sum(axis=1),axis=0).mul(100)
left=np.zeros(len(MAIN_GROUPS))
for category,color in zip(["Reef_Check","Donner","Other"],["#157f78","#c87839","#8897a8"]):
    values=source_percent[category].to_numpy()
    axes[0].barh(range(len(MAIN_GROUPS)),values,left=left,label=category,color=color);left+=values
axes[0].set_yticks(range(len(MAIN_GROUPS)),[WRAPPED[g] for g in MAIN_GROUPS]);axes[0].invert_yaxis()
axes[0].set(title="Source composition",xlabel="Share of samples (%)",xlim=(0,100))
axes[0].legend(frameon=False,ncol=3,fontsize=7,loc="upper center",bbox_to_anchor=(.5,1.28))
im=axes[1].imshow(np.log10(year_counts.to_numpy()+1),aspect="auto",cmap="Blues",interpolation="nearest")
years=year_counts.columns.to_numpy(); ticks=np.where(years%10==0)[0]
axes[1].set_xticks(ticks,years[ticks]);axes[1].set_yticks(range(len(MAIN_GROUPS)),[WRAPPED[g] for g in MAIN_GROUPS],fontsize=7)
axes[1].set(title="Annual coverage",xlabel="Recorded year")
fig.colorbar(im,ax=axes[1],label="log10(sample count + 1)",shrink=.8)
save(fig,"03_source_year_coverage.png")

# %% 10. Malaysian hexbin and separate Malaysia/rest-of-world heatmaps
fig,axes=plt.subplots(1,2,figsize=(9.0,2.9),layout="constrained")
for ax,predictor,label in zip(axes,PREDICTORS,["SSTA_DHW (Degree Heating Weeks)","Turbidity (Kd490; 1/m)"]):
    pair=malaysia[[predictor,"Percent_Bleaching"]].dropna()
    bins=ax.hexbin(pair[predictor],pair.Percent_Bleaching,gridsize=34,mincnt=1,bins="log",cmap="viridis")
    ax.set(title=f"Malaysia: {predictor}",xlabel=label,ylabel="Bleaching (%)",ylim=(-2,102))
    fig.colorbar(bins,ax=ax,label="Sample count (log colour)")
save(fig,"04_malaysia_hexbin.png")
HEAT_COLUMNS=SUMMARY_VARIABLES
heat_labels=["Bleaching","SSTA DHW","Turbidity","Depth","Shore distance"]
fig,axes=plt.subplots(1,2,figsize=(9.0,3.55),layout="constrained")
for ax,label,frame in zip(axes,[MALAYSIA,REST_WORLD],[malaysia,rest_world]):
    matrix=frame[HEAT_COLUMNS].corr(method="spearman")
    scope="malaysia" if label==MALAYSIA else "rest_world"
    matrix.to_csv(TABLES/f"{scope}_spearman_matrix.csv")
    frame[HEAT_COLUMNS].notna().astype(int).T.dot(frame[HEAT_COLUMNS].notna().astype(int)).to_csv(TABLES/f"{scope}_heatmap_pair_counts.csv")
    im=ax.imshow(matrix,vmin=-1,vmax=1,cmap="RdBu_r")
    ax.set_xticks(range(5),heat_labels,rotation=32,ha="right",fontsize=8);ax.set_yticks(range(5),heat_labels,fontsize=8)
    ax.set_title("Malaysia" if label==MALAYSIA else "Rest of world (all non-Malaysian)",fontsize=10)
    for i in range(5):
        for j in range(5):
            value=matrix.iloc[i,j]; ax.text(j,i,f"{value:.2f}",ha="center",va="center",fontsize=8,color="white" if abs(value)>.65 else "black")
fig.colorbar(im,ax=axes,label="Descriptive Spearman rho",shrink=.8)
save(fig,"05_two_scope_heatmaps.png")

# %% 11. Verify the partition, counts and reproducibility information
verification={"random_seed":SEED,"input_sha256":hashlib.sha256(RAW.read_bytes()).hexdigest(),
    "input_md5":hashlib.md5(RAW.read_bytes()).hexdigest(),"dataset_version":"BCO-DMO Version 2, 2022-10-14",
    "raw_rows":len(raw),"raw_columns":len(raw.columns),"global_samples":len(analysis),
    "global_sites":int(analysis.Site_ID.nunique()),"exclusive_group_names":MAIN_GROUPS,
    "context_group_names":[REST_WORLD,REEF_CHECK_COMPARATOR],"reef_check_window_start":WINDOW_START,
    "reef_check_window_end":WINDOW_END,"sea_country_whitelist":SEA_COUNTRIES,
    "sea_present_countries":sea.index.tolist(),"malaysia_multiple_date_sites":int(malaysia.groupby("Site_ID").Date.nunique().gt(1).sum()),
    "inference_run":False,"unverified_numbers":[],"python":platform.python_version(),"pandas":pd.__version__,
    "numpy":np.__version__,"matplotlib":matplotlib.__version__,
    "decisions_for_group":["The non-Malaysian Reef_Check row overlaps the exclusive geographical groups.",
        "The common source/window does not pair individual survey years or sites.",
        "The site-level association is between pair-aligned site means.",
        "The pooled Rest of world summaries/heatmap include Other Southeast Asia; the exclusive remainder does not."]}
assert verification["input_md5"]=="42a6f10a6efa9e6b926d04b86b45a19f"
assert sum(len(groups[label]) for label in MAIN_GROUPS)==len(analysis)
assert sum(len(site_groups[label]) for label in MAIN_GROUPS)==len(sites)
assert int(cleaning.loc[cleaning.scope.eq("Global"),"raw_samples"].iloc[0])==len(analysis)+int(outcome_counts.eq(0).sum())+len(conflict_ids)
(ROOT/"outputs/verification.json").write_text(json.dumps(verification,indent=2),encoding="utf-8")
print(f"Verified exclusive partition: {len(analysis):,} samples, {len(sites):,} sites.")
print(f"Malaysian Reef_Check observed window: {WINDOW_START}-{WINDOW_END}.")

