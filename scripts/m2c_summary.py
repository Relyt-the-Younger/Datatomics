"""Milestone 2c summary per results/M2c_PREREGISTRATION.md."""
import glob, json, os
from scipy.stats import mannwhitneyu
rows = []
for f in sorted(glob.glob("runs/m2c/*.jsonl")):
    r = [json.loads(l) for l in open(f)]
    _, mode, s = os.path.basename(f)[:-6].split("_")
    rows.append(dict(mode=mode, seed=int(s[1:]), last=r[-1]["epoch"],
                     persistence=sum(d["rep"] >= 0.10 for d in r) / len(r),
                     rep_final=r[-1]["rep"], par_final=r[-1]["par"],
                     collapsed=r[-1]["rep"] < 0.01, conserved=all(d["conserved"] for d in r)))
json.dump(rows, open("runs/m2c/summary.json", "w"), indent=1)
for m in ("space", "mixed"):
    sub = [x for x in rows if x["mode"] == m]
    print(m, [(x["seed"], round(x["persistence"], 2), round(x["rep_final"], 2), round(x["par_final"], 2)) for x in sub],
          "collapsed", sum(x["collapsed"] for x in sub), "of", len(sub))
sp = [x["persistence"] for x in rows if x["mode"] == "space"]; mx = [x["persistence"] for x in rows if x["mode"] == "mixed"]
print("p(space > mixed) =", mannwhitneyu(sp, mx, alternative="greater").pvalue,
      "| complete:", sum(x["last"] == 12000 for x in rows), "| conserved:", all(x["conserved"] for x in rows))
