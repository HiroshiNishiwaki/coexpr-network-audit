# Summary for 198 (post hoc). Rules: results/check/判定基準_最終条件の細胞分け_計算前.md
import csv, glob, math, sys, numpy as np
from scipy.stats import wilcoxon
rng = np.random.default_rng(20261216)
def ci(v, B=10000): v = np.asarray(v); return np.percentile(np.median(rng.choice(v, (B, len(v))), axis=1), [2.5, 97.5])  # as in fig4.py
fl = lambda x: float(x) if x not in ("", "NA", "NaN") else math.nan
R = [r for f in sorted(glob.glob("results/truth/sc_final_cells/*.csv")) for r in csv.DictReader(open(f)) if r["truth"] == "chip" and r["me"] == "base"]
O = {(r["ds"], r["ct"], r["axis"]): r for r in csv.DictReader(open("results/truth/sc_final_all.csv")) if r["truth"] == "chip" and r["me"] == "base"}
# check 1: rescored donor (and settings) rows equal the saved ones
bad = 0; n = 0
for r in R:
    if r["axis"].endswith("_rescored"):
        o = O.get((r["ds"], r["ct"], r["axis"].split("_")[0]))
        for c in ("sig", "top20", "top20n"):
            a, b = fl(r[c]), fl(o[c]) if o else math.nan; n += 1
            if not (math.isnan(a) and math.isnan(b)) and not (abs(a - b) < 1e-9): bad += 1
print("check 1: rescored values", n, "mismatches", bad)
C = {(r["ds"], r["ct"]): r for r in R if r["axis"] == "C"}
units = [k for k in C if (k[0], k[1], "D") in O and math.isfinite(fl(C[k]["top20"])) and math.isfinite(fl(O[(k[0], k[1], "D")]["top20"]))]
print("units with both", len(units), "of cell-split units", len(C), "of donor-split units", sum(1 for k in O if k[2] == "D"))
def dsmean(get):
    d = {}
    for k in units:
        v = get(k)
        if math.isfinite(v): d.setdefault(k[0], []).append(v)
    return {s: float(np.mean(v)) for s, v in d.items()}
cell = dsmean(lambda k: 100 * fl(C[k]["top20"])); don = dsmean(lambda k: 100 * fl(O[(k[0], k[1], "D")]["top20"])); rnd = dsmean(lambda k: 100 * fl(O[(k[0], k[1], "D")]["top20n"]))
cellr = dsmean(lambda k: 100 * fl(C[k]["top20n"]))
out = []
for name, d in (("Cells split", cell), ("Donors split", don), ("Donors split, random targets", rnd), ("Cells split, random targets", cellr)):
    v = list(d.values()); l, h = ci(v); out.append([name, len(v), round(float(np.median(v)), 2), round(l, 2), round(h, 2)]); print(out[-1])
ds = sorted(set(cell) & set(don)); p = wilcoxon([cell[s] for s in ds], [don[s] for s in ds]).pvalue
print("cells < donors in", sum(cell[s] < don[s] for s in ds), "of", len(ds), "data sets; paired Wilcoxon P =", round(p, 4))
with open("results/truth/sc_final_cells_summary.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["condition", "n_datasets", "median_pct", "ci_low", "ci_high"]); w.writerows(out); w.writerow(["cells_vs_donors_wilcoxon_p", len(ds), round(p, 6), "", ""])
