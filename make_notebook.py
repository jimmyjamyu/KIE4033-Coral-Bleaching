"""Execute the cell-based analysis and embed its five figures in a notebook."""
from pathlib import Path
import base64
import contextlib
import io
import json
import re

root=Path(__file__).resolve().parent
parts=re.split(r"(?m)^# %% ",(root/"analysis.py").read_text(encoding="utf-8"))[1:]
intro="""# Malaysia in global coral-bleaching observations

KIE4033 Assignment 1: Introduction, Data Understanding/Preparation and EDA.

**Research questions**
1. Does recorded bleaching in Malaysia differ from the rest of the world and other Southeast Asian locations?
2. Does the association of bleaching with SSTA_DHW or turbidity differ between Malaysia and the comparison groups?
3. Does recorded bleaching differ by exposure category within Malaysia?

The main groups are **Malaysia**, **Other Southeast Asia**, and **Rest of world excluding Southeast Asia**. Every retained sample and site belongs to exactly one of these geographical groups. The pooled **Rest of world (all non-Malaysian locations)** and **Reef_Check 2003-2019 (non-Malaysian)** are separate contextual/sensitivity views and overlap the geographical groups.

All coefficients and tables are descriptive. Preserve the original CSV in data/raw and run the cells in order. Dataset attribution: van Woesik and Burkepile (2022), BCO-DMO Version 2, CC BY 4.0, https://doi.org/10.26008/1912/bco-dmo.773466.2 . Database paper: van Woesik and Kratochwill (2022), https://doi.org/10.1038/s41597-022-01121-y .
"""
notes=[
"Set relative project paths and seed 4033. The full data are used; no random subsampling is performed. nd is decoded as missing, while zero bleaching remains a valid observation.",
"Check date consistency, identifiers, coordinates and meaningful numerical ranges. Retain the raw missingness audit.",
"Check the joined records before collapsing identical Sample_ID outcomes. Preserve conflicting records in an audit and show the global and Malaysian cleaning flows separately.",
"Assign exclusive_group before defining pooled views. The Reef_Check window is derived from the observed Malaysian Reef_Check years, rather than typed from an older version. Only the exclusive groups partition the data.",
"Filter the eligible records before site averaging. For site associations, mean bleaching and mean predictor use identical complete survey pairs. Every shared file preserves exclusive_group.",
"Recompute group results at sample and site level. The separate summary table contains n, mean, sample SD, median, Q1, Q3 and missing counts for all five selected variables, for Malaysia and pooled Rest of world.",
"Bands are 0%, >0–10%, >10–50% and >50%, with every outcome included exactly once. They are descriptive intervals. Source and year tables show the observation coverage.",
"ECDF: the curve height at x is the share at or below x. The second figure shows sample percentages in each bleaching band for the three exclusive groups.",
"The source plot separates Reef_Check, Donner and Other. Annual coverage uses log10(count+1) colour, including zeros for years without retained records.",
"Hexbin counts nearby Malaysian observations; logarithmic count colour reveals dense and sparse regions. Separate heatmaps compare Malaysia with pooled Rest of world; their coefficients use complete pairs and average tied ranks.",
"The final assertions verify the partition and cleaning totals. Checksums, actual window, package versions and remaining group choices are saved in verification.json."
]
figure_map={7:["01_exclusive_ecdf.png","02_bleaching_bands.png"],8:["03_source_year_coverage.png"],
            9:["04_malaysia_hexbin.png","05_two_scope_heatmaps.png"]}
cells=[{"cell_type":"markdown","metadata":{},"source":intro.splitlines(True)}]
namespace={"__name__":"__main__","__file__":str(root/"analysis.py")}
for index,part in enumerate(parts):
    title,code=part.split("\n",1)
    cells.append({"cell_type":"markdown","metadata":{},"source":[f"## {title}\n\n",notes[index]]})
    capture=io.StringIO()
    with contextlib.redirect_stdout(capture):exec(compile(code,f"notebook-cell-{index+1}","exec"),namespace)
    outputs=[]
    if capture.getvalue():outputs.append({"output_type":"stream","name":"stdout","text":capture.getvalue().splitlines(True)})
    for name in figure_map.get(index,[]):
        outputs.append({"output_type":"display_data","metadata":{},"data":{
            "image/png":base64.b64encode((root/"outputs/figures"/name).read_bytes()).decode("ascii"),"text/plain":[name]}})
    cells.append({"cell_type":"code","metadata":{},"execution_count":index+1,"source":code.splitlines(True),"outputs":outputs})
for index,cell in enumerate(cells):cell["id"]=f"exclusive-{index:02d}"
notebook={"nbformat":4,"nbformat_minor":5,"cells":cells,"metadata":{
    "kernelspec":{"name":"python3","display_name":"Python 3","language":"python"},
    "language_info":{"name":"python","version":namespace["platform"].python_version()}}}
(root/"Coral_Bleaching_EDA.ipynb").write_text(json.dumps(notebook,indent=1),encoding="utf-8")
print(f"Saved {len(parts)} executed code cells and five embedded figures.")
