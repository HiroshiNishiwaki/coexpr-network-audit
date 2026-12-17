#!/usr/bin/env python3
"""Plan donors (N) and cells per donor (M) for single-cell co-expression studies.

Helper for the variance model of Fig. 6 (script 189_variance.R, ported unchanged):

    V(N, M) = sigma_d2 / N + sigma_c2 / (N * M)

V is the variance of a within-donor gene-gene correlation (Fisher z) averaged over
N donors with M cells each. sigma_d2 is variance between donors; sigma_c2 is variance
from sampling cells; tau2 is the variance of true correlations across gene pairs.

Outputs
  M0      = sigma_c2 / sigma_d2          cells per donor at which the two terms are equal
  share   = M / (M + M0)                 share of V due to donors
  N(R, M) = R/(1-R) * (sigma_d2 + sigma_c2/M) / tau2
                                         donors for reproducibility R = tau2/(tau2+V)
                                         (R = 0.8 gives 4(sigma_d2 + sigma_c2/M)/tau2, as in Fig. 6c)
  M*(r)   = sqrt(r * sigma_c2 / sigma_d2)
                                         cost-optimal cells per donor, r = cost of a donor / cost of a cell

Usage
  # from pilot data: counts (rows = cells, columns = genes, first column = cell id) and a
  # two-column file of cell id and donor id (CSV or TSV, with header)
  python coexpr_design.py --counts pilot_counts.csv --donors pilot_donors.csv
  # from components you already have
  python coexpr_design.py --sigma-d2 0.002 --sigma-c2 4.5 --tau2 0.004
  # check that the formulas reproduce Fig. 6 from the saved components
  python coexpr_design.py --check-fig6 results/truth/variance.csv

Estimation (as in the paper): the 300 most widely detected genes; log1p(counts / cell total
x 1e4); donors with >= 100 cells (>= 4 donors required); per donor, two disjoint halves of
m cells (m = 50, and m = 25 as a check), 20 repeats. With >= 8 donors, a hold-out check
estimates components from half of the donors and predicts the variance observed in the other
half (100 cells per donor). Run it on one cell type at a time.

Limitations (read before use)
  * The model describes correlations within donors. It does not include differences in mean
    expression between donors, which also affect networks built from pooled cells.
  * sigma_d2 mixes biological, disease and technical differences between donors.
  * Numbers concern the reproducibility of gene-gene correlations, not of modules or of
    recovered targets.
  * Values beyond the cells per donor in the pilot are extrapolations; estimates from few
    donors are imprecise, and pilot donors should resemble the planned study.
  * This is a planning aid, not a guarantee: no number of cells or donors is safe in general.

Requires numpy only (scipy is used for --mtx input if given).
"""
import argparse, csv, math, sys
import numpy as np

SEED = 20261216


# ---------------------------------------------------------------- estimation (port of 189)
def fz(Y, up):
    """Fisher z of gene-gene correlations among cells (rows of Y), upper triangle."""
    with np.errstate(invalid="ignore", divide="ignore"):
        C = np.corrcoef(Y, rowvar=False)
    z = C[up]
    z[~np.isfinite(z)] = 0
    return np.arctanh(np.clip(z, -.99, .99))


def comp(Ys, m, up, rng, B=20):
    """Returns (sigma_d2, sigma_c2, tau2), averaged over B split-half repeats."""
    out = []
    for _ in range(B):
        Z1, Z2 = [], []
        for Y in Ys:
            i = rng.choice(Y.shape[0], 2 * m, replace=False)
            Z1.append(fz(Y[i[:m]], up)); Z2.append(fz(Y[i[m:]], up))
        Z1 = np.array(Z1).T; Z2 = np.array(Z2).T          # gene pairs x donors
        n = Z1.shape[1]
        d1 = Z1 - Z1.mean(1, keepdims=True); d2 = Z2 - Z2.mean(1, keepdims=True)
        c1 = (d1 * d2).sum(1) / (n - 1)
        v = ((d1 ** 2).sum(1) + (d2 ** 2).sum(1)) / (2 * (n - 1))
        cv, tv = c1.mean(), v.mean()
        tau = np.cov(Z1.mean(1), Z2.mean(1))[0, 1] - cv / n
        out.append((cv, (tv - cv) * m, tau))
    return np.mean(out, axis=0)


def estimate(X, donor, ngenes=300, min_cells=100, rng=None):
    """X: cells x genes counts (numpy array); donor: array of donor ids per cell."""
    rng = rng or np.random.default_rng(SEED)
    donor = np.asarray(donor)
    u, k = np.unique(donor, return_counts=True); u = u[k >= min_cells]
    if len(u) < 4:
        sys.exit(f"Only {len(u)} donors have >= {min_cells} cells; at least 4 are needed.")
    keep = np.isin(donor, u); X = X[keep]; donor = donor[keep]
    s = X.sum(1, keepdims=True).astype(float); s[s == 0] = 1
    det = (X > 0).mean(0)
    g = np.argsort(-det, kind="stable")[:ngenes]
    Y = np.log1p(X[:, g] / s * 1e4)
    up = np.triu_indices(len(g), 1)
    Ys = [Y[donor == q] for q in u]
    res = dict(donors=len(u), genes=len(g), detection=float((X[:, g] > 0).mean()))
    res["sigma_d2"], res["sigma_c2"], res["tau2"] = comp(Ys, 50, up, rng)
    res["sigma_d2_m25"], res["sigma_c2_m25"], _ = comp(Ys, 25, up, rng)
    if len(u) >= 8:                                     # hold-out check, as in Fig. 6e
        q = []
        for _ in range(10):
            k = rng.permutation(len(u)); h = len(u) // 2
            p = comp([Ys[i] for i in k[:h]], 25, up, rng, 5)
            r = [Ys[i] for i in k[h:]]; n = len(r) // 2
            mz = lambda w: np.mean([fz(Q[rng.choice(Q.shape[0], 100, replace=False)], up) for Q in w], axis=0)
            o = np.mean((mz(r[:n]) - mz(r[n:2 * n])) ** 2) / 2
            q.append((p[0] / n + p[1] / (n * 100), o))
        res["holdout_predicted"], res["holdout_observed"] = np.mean(q, axis=0)
    return res


# ---------------------------------------------------------------- design quantities (Fig. 6)
def m0(sd2, sc2): return sc2 / sd2
def donor_share(sd2, sc2, M): return M / (M + m0(sd2, sc2))
def variance(sd2, sc2, N, M): return sd2 / N + sc2 / (N * M)
def reproducibility(sd2, sc2, tau2, N, M): return tau2 / (tau2 + variance(sd2, sc2, N, M))
def donors_needed(sd2, sc2, tau2, M, R=.8): return R / (1 - R) * (sd2 + sc2 / M) / tau2
def m_opt(sd2, sc2, r): return math.sqrt(r * sc2 / sd2)


def report(sd2, sc2, tau2, cells=(50, 100, 500, 1000, 5000), R=(.7, .8, .9), ratios=(100, 1000, 10000)):
    if sd2 <= 0 or tau2 <= 0:
        sys.exit("sigma_d2 and tau2 must be positive (estimates <= 0 were excluded in the paper).")
    print(f"\nsigma_d2 = {sd2:.4g}   sigma_c2 = {sc2:.4g}   tau2 = {tau2:.4g}")
    print(f"Equal point M0 = sigma_c2/sigma_d2 = {m0(sd2, sc2):,.0f} cells per donor")
    print("  (below M0, cell sampling adds more variance than donors; in the paper's 11 data sets the median was ~2,400, range 267 to ~30,000)")
    print("\nCells per donor | donor share of V | donors needed for reproducibility " + " / ".join(f"{r:g}" for r in R))
    for M in cells:
        print(f"{M:>15,} | {100 * donor_share(sd2, sc2, M):>15.0f}% | " + " / ".join(f"{math.ceil(donors_needed(sd2, sc2, tau2, M, r)):,}" for r in R))
    print("\nCost of one donor / cost of one cell -> cost-optimal cells per donor M*")
    for r in ratios:
        print(f"{r:>10,} -> {m_opt(sd2, sc2, r):,.0f}")
    print("\nSee the limitations in --help: correlations only, within donors, extrapolated beyond the pilot.")


def check_fig6(path):
    """Recompute Fig. 6 medians (cell types -> data set median -> median over data sets)."""
    rows = [r for r in csv.DictReader(open(path)) if r.get("sd2") not in ("", "NA", None)]
    rows = [{**r, **{k: float(r[k]) for k in ("sd2", "sc2", "tau2")}} for r in rows]
    rows = [r for r in rows if r["sd2"] > 0 and r["tau2"] > 0]
    ds = sorted({r["ds"] for r in rows})
    by = lambda f: [float(np.median([f(r) for r in rows if r["ds"] == d])) for d in ds]
    med = lambda f: float(np.median(by(f)))
    print(f"{len(rows)} cell types, {len(ds)} data sets")
    print("M0 median", round(med(lambda r: m0(r["sd2"], r["sc2"]))))
    print("donor share % at 100/500/1000:", [round(100 * float(np.median([M / (M + e) for e in by(lambda r: m0(r['sd2'], r['sc2']))]))) for M in (100, 500, 1000)])
    print("N for R=0.8 at 100/500/1000:", [round(med(lambda r, M=M: donors_needed(r["sd2"], r["sc2"], r["tau2"], M))) for M in (100, 500, 1000)])
    print("M* at cost ratio 100/1000/10000:", [round(med(lambda r, q=q: m_opt(r["sd2"], r["sc2"], q))) for q in (100, 1000, 10000)])


def read_counts(path):
    if path.endswith(".mtx") or path.endswith(".mtx.gz"):
        from scipy.io import mmread
        return np.asarray(mmread(path).todense()).T, None    # 10x layout: genes x cells
    d = "\t" if path.endswith((".tsv", ".txt")) else ","
    with open(path) as f:
        r = csv.reader(f, delimiter=d); next(r); ids, X = [], []
        for row in r: ids.append(row[0]); X.append([float(v) for v in row[1:]])
    return np.array(X), ids


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--counts", help="cells x genes counts (CSV/TSV, header, first column cell id), or a 10x .mtx (genes x cells)")
    a.add_argument("--donors", help="CSV/TSV with header: cell id, donor id (for .mtx: one donor per line, same order as cells)")
    a.add_argument("--sigma-d2", type=float); a.add_argument("--sigma-c2", type=float); a.add_argument("--tau2", type=float)
    a.add_argument("--check-fig6", metavar="variance.csv")
    a.add_argument("--seed", type=int, default=SEED)
    o = a.parse_args()
    if o.check_fig6:
        return check_fig6(o.check_fig6)
    if o.counts:
        X, ids = read_counts(o.counts)
        d = "\t" if o.donors.endswith((".tsv", ".txt")) else ","
        lab = list(csv.reader(open(o.donors), delimiter=d))[1:]
        if ids is None:
            donor = [x[-1] for x in lab]
        else:
            m = {x[0]: x[1] for x in lab}; donor = [m.get(i) for i in ids]
            k = np.array([x is not None for x in donor]); X = X[k]; donor = [x for x in donor if x is not None]
        e = estimate(X, donor, rng=np.random.default_rng(o.seed))
        print(f"{e['donors']} donors with >= 100 cells; {e['genes']} genes; detection {e['detection']:.2f}")
        print(f"Check, m = 25 vs 50: sigma_c2 ratio {e['sigma_c2_m25'] / e['sigma_c2']:.2f}, sigma_d2 ratio {e['sigma_d2_m25'] / e['sigma_d2']:.2f} (expect ~1)")
        if "holdout_predicted" in e:
            print(f"Hold-out donors: predicted / observed variance = {e['holdout_predicted'] / e['holdout_observed']:.2f} (paper median 1.19)")
        return report(e["sigma_d2"], e["sigma_c2"], e["tau2"])
    if None in (o.sigma_d2, o.sigma_c2, o.tau2):
        a.error("give --counts and --donors, or all of --sigma-d2, --sigma-c2 and --tau2")
    report(o.sigma_d2, o.sigma_c2, o.tau2)


if __name__ == "__main__":
    main()
