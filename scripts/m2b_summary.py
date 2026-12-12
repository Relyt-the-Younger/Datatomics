"""Milestone 2b summary per results/M2b_PREREGISTRATION.md, plus a robustness variant
that only counts parasite readings taken when the sample held >= 10% replicators
(with fewer hosts the hijack test rests on one or two tapes and is noisy)."""
import glob, json, os
from scipy.stats import mannwhitneyu
rows = []
for f in sorted(glob.glob("runs/m2b/*.jsonl")):
    r = [json.loads(l) for l in open(f)]
    name = os.path.basename(f)[:-6]; _, mode, s = name.split("_")
    ign_i = next((i for i, d in enumerate(r) if d["rep"] >= 0.10 and d["hoe"] > 2), None)
    post = r[ign_i:] if ign_i is not None else []
    rows.append(dict(run=name, mode=mode, seed=int(s[1:]), last=r[-1]["epoch"],
                     ignition=r[ign_i]["epoch"] if ign_i is not None else None,
                     persistence=(sum(d["rep"] >= 0.10 for d in post) / len(post)) if post else None,
                     par_max=max(d["par"] for d in r),
                     par_max_robust=max([d["par"] for d in r if d["rep"] >= 0.10] or [0]),
                     rep_final=r[-1]["rep"], par_final=r[-1]["par"],
                     conserved=all(d["conserved"] for d in r)))
json.dump(rows, open("runs/m2b/summary.json", "w"), indent=1)
ig = [x for x in rows if x["ignition"] is not None]
for m in ("space", "mixed"):
    sub = [x for x in ig if x["mode"] == m]
    print(m, "ignited", len(sub), "of", sum(x["mode"] == m for x in rows),
          [(x["seed"], x["ignition"], round(x["persistence"], 2), round(x["par_max"], 2), round(x["par_max_robust"], 2), round(x["rep_final"], 2)) for x in sub])
print("parasites>=5% in ignited runs (pre-registered):", sum(x["par_max"] >= 0.05 for x in ig),
      "| robust:", sum(x["par_max_robust"] >= 0.05 for x in ig))
sp = [x["persistence"] for x in ig if x["mode"] == "space"]; mx = [x["persistence"] for x in ig if x["mode"] == "mixed"]
print("persistence space", sp, "mixed", mx,
      "p =", mannwhitneyu(sp, mx, alternative="greater").pvalue if len(sp) >= 3 and len(mx) >= 3 else "undetermined (<3 ignited in a mode)")
print("all conserved:", all(x["conserved"] for x in rows), "| runs:", len(rows), "| complete:", sum(x["last"] == 30000 for x in rows))
