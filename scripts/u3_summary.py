"""U3 summary per results/U3_PREREGISTRATION.md."""
import glob, json, os
import numpy as np
from scipy.stats import mannwhitneyu
rows = []
for f in sorted(glob.glob("runs/u3/*.jsonl")):
    r = [json.loads(l) for l in open(f) if l.strip()]
    if not r:
        continue
    name = os.path.basename(f)[:-6]          # from_q32_s3_q1000_s2
    parts = name.split("_")
    origin = "selective-born" if parts[1] == "q32" else "blind-born"
    soup = parts[1] + "_" + parts[2]; mode = "selective" if parts[3] == "q32" else "blind"
    q = [d for d in r if d["epoch"] >= 2000]
    nets = [d["net"] for d in q if "net" in d]
    div = [n["lineage_div_rarefied"] for n in nets if n.get("lineage_div_rarefied") is not None]
    rows.append(dict(name=name, soup=soup, origin=origin, mode=mode, last=r[-1]["epoch"],
                     O1=float(np.mean([d["rep"] for d in q])) if q else None,
                     O2=float(np.mean([abs(d["Qmean"]) for d in q])) if q else None,
                     O3=float(np.mean([d["pairs"] / 500 for d in q])) if q else None,
                     O4=float(np.mean(div)) if div else None,
                     big=float(np.mean([n["n_big_cores"] for n in nets])) if nets else None,
                     conserved=all(d["conserved"] for d in r)))
json.dump(rows, open("runs/u3/summary.json", "w"), indent=1)
done = [x for x in rows if x["last"] == 10000]
print("complete", len(done), "of", len(rows), "| conserved", all(x["conserved"] for x in rows))
med = lambda L, k: round(float(np.median([x[k] for x in L if x[k] is not None])), 3) if [x for x in L if x[k] is not None] else None
for o in ("selective-born", "blind-born"):
    for m in ("selective", "blind"):
        L = [x for x in done if x["origin"] == o and x["mode"] == m]
        print(f"{o:15s} under {m:9s} n={len(L)}  rep {med(L,'O1')}  |Q| {med(L,'O2')}  pairs/epoch {med(L,'O3')}  diversity {med(L,'O4')}  big cores {med(L,'big')}")
S = [x for x in done if x["mode"] == "selective"]; B = [x for x in done if x["mode"] == "blind"]
if len(S) >= 3 and len(B) >= 3:
    tests = [("O1", B, S), ("O2", S, B), ("O3", B, S)]
    ps = []
    for k, hi, lo in tests:
        p = mannwhitneyu([x[k] for x in hi], [x[k] for x in lo], alternative="greater").pvalue
        ps.append((p, k))
    ps.sort(); holm = {}; prev = 0
    for i, (p, k) in enumerate(ps):
        prev = max(prev, min(1, (3 - i) * p)); holm[k] = prev
    for p, k in sorted(ps, key=lambda t: t[1]):
        print(k, "p =", round(p, 5), "Holm", round(holm[k], 5))
    s4 = [x["O4"] for x in S if x["O4"] is not None]; b4 = [x["O4"] for x in B if x["O4"] is not None]
    if s4 and b4:
        print("O4 two-sided p =", round(mannwhitneyu(s4, b4).pvalue, 4), "n", len(s4), len(b4))
