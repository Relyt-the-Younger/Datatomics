"""Milestone 2c summary per results/M2e_PREREGISTRATION.md."""
import glob, json, os
from scipy.stats import mannwhitneyu
rows = []
for f in sorted(glob.glob("runs/m2e/*.jsonl")):
    r = [json.loads(l) for l in open(f)]
    lvl, mode, s = os.path.basename(f)[:-6].split("_")
    rows.append(dict(level=lvl[5:], mode=mode, seed=int(s[1:]), last=r[-1]["epoch"],
                     persistence=sum(d["rep"] >= 0.10 for d in r) / len(r),
                     rep_final=r[-1]["rep"], par_final=r[-1]["par"],
                     collapsed=r[-1]["rep"] < 0.01, conserved=all(d["conserved"] for d in r)))
json.dump(rows, open("runs/m2e/summary.json", "w"), indent=1)
for lvl in sorted(set(x["level"] for x in rows), key=float):
    L = [x for x in rows if x["level"] == lvl]
    for m in ("space", "mixed"):
        sub = [x for x in L if x["mode"] == m]
        print(lvl, m, [(x["seed"], round(x["persistence"], 2), round(x["rep_final"], 2), round(x["par_final"], 2)) for x in sub],
              "collapsed", sum(x["collapsed"] for x in sub), "of", len(sub))
    sp = [x["persistence"] for x in L if x["mode"] == "space"]; mx = [x["persistence"] for x in L if x["mode"] == "mixed"]
    if sp and mx:
        print(lvl, "p(space > mixed) =", round(mannwhitneyu(sp, mx, alternative="greater").pvalue, 4),
              "| complete:", sum(x["last"] == 12000 for x in L), "of", len(L))
print("conserved:", all(x["conserved"] for x in rows))
