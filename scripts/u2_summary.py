"""U2 summary per results/U2_PREREGISTRATION.md."""
import glob, json, os
from scipy.stats import fisher_exact
rows = []
for f in sorted(glob.glob("runs/u2/*.jsonl")):
    r = [json.loads(l) for l in open(f) if l.strip()]
    if not r:
        continue
    name = os.path.basename(f)[:-6]; arm = name.split("_")[0]
    p1 = [d["epoch"] for d in r if d["rep"] >= 0.10 and d["hoe"] > 2]
    p1b = [d["epoch"] for d in r if d["hoe"] > 2]
    nets = [d for d in r if "net" in d]
    after = [d for d in nets if p1b and d["epoch"] >= p1b[0]]
    def net(d):
        n = d["net"]
        return dict(epoch=d["epoch"], events=n["events"], self_copy=round(n["self_copy_share"], 2),
                    big=n["n_big_cores"], largest=round(max(n["big_core_shares"], default=0.0), 3),
                    raf=round(n["raf_share"], 2))
    rows.append(dict(name=name, arm=arm, last=r[-1]["epoch"], P1=bool(p1), P1b=bool(p1b),
                     P1_epoch=p1[0] if p1 else None, P1b_epoch=p1b[0] if p1b else None,
                     max_rep=max(d["rep"] for d in r), rep_final=r[-1]["rep"], hoe_final=round(r[-1]["hoe"], 2),
                     net_first=net(after[0]) if after else None, net_last=net(after[-1]) if after else None,
                     conserved=all(d["conserved"] for d in r)))
json.dump(rows, open("runs/u2/summary.json", "w"), indent=1)
print("complete:", sum(x["last"] == 30000 for x in rows), "of", len(rows), "| conserved:", all(x["conserved"] for x in rows))
for arm in ("q32", "q1000", "null"):
    A = [x for x in rows if x["arm"] == arm]
    print(f"{arm}: runs {len(A)}  P1 ignited {sum(x['P1'] for x in A)}  P1b activity {sum(x['P1b'] for x in A)}")
    for x in A:
        if x["P1b"]:
            print("   ", x["name"], "P1 at", x["P1_epoch"], "P1b at", x["P1b_epoch"], "max rep", round(x["max_rep"], 2),
                  "final rep", round(x["rep_final"], 2), "hoe", x["hoe_final"], "\n      net first", x["net_first"], "\n      net last ", x["net_last"])
C = [x for x in rows if x["arm"] == "q32" and x["last"] == 30000]; B = [x for x in rows if x["arm"] == "q1000" and x["last"] == 30000]
for k in ("P1", "P1b"):
    a, b = sum(x[k] for x in C), sum(x[k] for x in B)
    print(k, "C", a, "/", len(C), "B", b, "/", len(B), "Fisher p =", round(fisher_exact([[a, len(C) - a], [b, len(B) - b]])[1], 3))
