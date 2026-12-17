# Human blind re-reading vs AI labels (判定基準_監査の人間ブラインド読み直し_計算前.md). Run once, after answers are filled.
# Usage: python scripts/pmc_type_human.py results/pmc_trend/blind/answers.csv
import csv, sys, json, random, collections
d = json.load(open("results/pmc_trend/type_reading_sample.json"))
ai = {int(r["idx"]): r["label"] for r in csv.DictReader(open("results/pmc_trend/type_reading_labels.csv"))}
key = {r["blind_id"]: int(r["idx"]) for r in csv.DictReader(open("release/blind_key_DO_NOT_OPEN.csv"))}
ans = {r["blind_id"].strip(): r["answer"].strip().upper() for r in csv.DictReader(open(sys.argv[1]))}
miss = [b for b in key if ans.get(b) not in ("A", "B", "C")]
if miss: sys.exit(f"missing or invalid answers: {miss}")
AI3 = {"strict": "A", "broad_only": "B", "none": "C", "general_only": "C"}
rows = [(b, key[b], d[key[b]]["period"], d[key[b]]["group"], ans[b], AI3[ai[key[b]]]) for b in sorted(key)]

def kappa(x, y):
    n = len(x); cats = sorted(set(x) | set(y)); po = sum(a == b for a, b in zip(x, y)) / n
    pe = sum((x.count(c) / n) * (y.count(c) / n) for c in cats); return po, (po - pe) / (1 - pe) if pe < 1 else float("nan")

h = [r[4] for r in rows]; a = [r[5] for r in rows]
po2, k2 = kappa([v == "A" for v in h], [v == "A" for v in a]); po3, k3 = kappa(h, a)
print(f"strict (A vs not A): agreement {po2:.3f}, Cohen kappa {k2:.3f}  [primary]")
print(f"three categories    : agreement {po3:.3f}, Cohen kappa {k3:.3f}")
print("confusion (rows human, cols AI):", dict(collections.Counter((x, y) for x, y in zip(h, a))))
pa = {}
for p in ["2015-18", "2019-21", "2022-25"]:
    s = [r for r in rows if r[2] == p]; pa[p] = sum((r[4] == "A") == (r[5] == "A") for r in s) / len(s)
    print(f"  {p}: strict agreement {pa[p]:.3f} (n={len(s)})")
print(f"  max - min agreement across periods: {max(pa.values()) - min(pa.values()):.3f}")
verdict = "high (>=0.80): keep numbers" if k2 >= .8 else "substantial (0.60-0.80): keep numbers, report disagreement" if k2 >= .6 else "<0.60: report human-based estimates alongside"
print("verdict:", verdict)

# Corrected rates from the human labels only (same formula and intervals as pmc_type_corrected.py).
N = {"2015-18": (293, 31, 82), "2019-21": (1750, 85, 321), "2022-25": (6454, 191, 948)}
random.seed(1); sim = {}
for name, ok in [("strict", {"A"}), ("broad", {"A", "B"})]:
    for p, (n, A_, Q_) in N.items():
        au = [r for r in rows if r[2] == p and r[3] == "auto"]; nr = [r for r in rows if r[2] == p and r[3] == "NR"]
        ka = sum(r[4] == "A" for r in au); kq = sum(r[4] in ok for r in nr); e = A_ * ka / len(au) + Q_ * kq / len(nr)
        s = []
        for _ in range(20000):
            rr = (A_ * random.betavariate(ka + .5, len(au) - ka + .5) + Q_ * random.betavariate(kq + .5, len(nr) - kq + .5)) / n
            s.append(random.betavariate(rr * n + .5, n - rr * n + .5))
        sim[name, p] = s; o = sorted(s)
        print(f"human {name:6s} {p}: auto precision {ka}/{len(au)}, NR {kq}/{len(nr)} -> {100*e/n:.1f}% (95% {100*o[500]:.1f}-{100*o[19500]:.1f})")
    z = sorted(100 * (u - v) for u, v in zip(sim[name, "2015-18"], sim[name, "2022-25"]))
    print(f"  human {name} drop 2015-18 -> 2022-25: {z[10000]:.1f} pt (95% {z[500]:.1f} to {z[19500]:.1f})"
          + ("  -> interval includes 0: weaken the abstract's decline wording" if z[500] <= 0 <= z[19500] else ""))
