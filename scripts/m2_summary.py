"""Milestone 2 summary per the pre-registration."""
import glob, json, os
from scipy.stats import mannwhitneyu
rows = []
for f in sorted(glob.glob("runs/m2/*.jsonl")):
    r = [json.loads(l) for l in open(f)]
    name = os.path.basename(f)[:-6]
    fam, mode, seed = name.rsplit("_", 2)
    rows.append(dict(run=name, family=fam, mode=mode, seed=int(seed[1:]), last_epoch=r[-1]["epoch"],
                     rep_start=r[0]["rep"], rep_final=sum(d["rep"] for d in r[-3:]) / 3,
                     par_max=max(d["par"] for d in r), conserved=all(d["conserved"] for d in r)))
json.dump(rows, open("runs/m2/summary.json", "w"), indent=1)
for fam in sorted(set(x["family"] for x in rows)):
    sp = [x["rep_final"] for x in rows if x["family"] == fam and x["mode"] == "space"]
    mx = [x["rep_final"] for x in rows if x["family"] == fam and x["mode"] == "mixed"]
    p = mannwhitneyu(sp, mx, alternative="greater").pvalue if sp and mx else None
    print(fam, "space", [round(v, 2) for v in sp], "mixed", [round(v, 2) for v in mx], "p(space>mixed)", p)
pre = [x for x in rows if x["family"] in ("full", "matter")]
print("runs with parasites >= 5%:", sum(x["par_max"] >= 0.05 for x in pre), "of", len(pre),
      "| max", max(x["par_max"] for x in pre), "| conservation held:", all(x["conserved"] for x in rows))
