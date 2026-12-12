"""Milestone 3 summary per results/M3_PREREGISTRATION.md."""
import glob, json, os
import numpy as np
from scipy.stats import spearmanr

rows = []
for f in sorted(glob.glob("runs/m3/*.jsonl")):
    r = [json.loads(l) for l in open(f) if l.strip()]
    if not r:
        continue
    name = os.path.basename(f)[:-6]
    soup, w, s = name.rsplit("_", 2)
    row = dict(name=name, soup=soup, width=int(w[1:]), seed=int(s[1:]), last=r[-1]["epoch"],
               rep_final=r[-1]["rep"], par_final=r[-1]["par"],
               conserved=all(d["conserved"] for d in r))
    for by in ("tag", "cluster"):
        q = [d for d in r if d["epoch"] >= 2000 and d[by]["events"] >= 200]
        row[by] = dict(
            n_meas=len(q),
            O1=float(np.mean([max(d[by]["big_core_shares"], default=0.0) for d in q])) if q else None,
            O2=float(np.mean([d[by]["n_big_cores"] for d in q])) if q else None,
            self_copy=float(np.mean([d[by]["self_copy_share"] for d in q])) if q else None,
            overlap=[d[by]["overlap_mean"] for d in q],
            raf_share=float(np.mean([d[by]["raf_share"] for d in q])) if q else None,
            O1_e0=max(r[0][by]["big_core_shares"], default=0.0), O2_e0=r[0][by]["n_big_cores"])
    rows.append(row)
json.dump(rows, open("runs/m3/summary.json", "w"), indent=1)
done = [x for x in rows if x["last"] == 6000]
print(f"complete {len(done)} of {len(rows)} started; conserved: {all(x['conserved'] for x in rows)}")
for by in ("tag", "cluster"):
    print(f"\n== species by {by} ==")
    for w in (16, 8, 4, 2):
        sub = [x for x in done if x["width"] == w]
        ok = [x for x in sub if x[by]["O1"] is not None]
        f = lambda k: np.median([x[by][k] for x in ok]) if ok else float('nan')
        print(f"w{w:>2}: runs {len(sub)}, net-extinct {len(sub)-len(ok)} | O1 largest core {f('O1'):.2f} "
              f"| O2 big cores {f('O2'):.1f} | self-copy {f('self_copy'):.2f} | raf {f('raf_share'):.2f} "
              f"| e0 O1 {np.median([x[by]['O1_e0'] for x in sub]) if sub else float('nan'):.2f} "
              f"O2 {np.median([x[by]['O2_e0'] for x in sub]) if sub else float('nan'):.1f} "
              f"| rep final {np.median([x['rep_final'] for x in sub]) if sub else float('nan'):.2f}")
    ok = [x for x in done if x[by]["O1"] is not None]
    if len(ok) >= 4:
        W = [x["width"] for x in ok]
        r1, p1 = spearmanr(W, [x[by]["O1"] for x in ok], alternative="greater")
        r2, p2 = spearmanr(W, [x[by]["O2"] for x in ok], alternative="less")
        ps = sorted([(p1, "O1"), (p2, "O2")])
        holm = {ps[0][1]: min(1, 2 * ps[0][0]), ps[1][1]: min(1, max(2 * ps[0][0], ps[1][0]))}
        print(f"O1 rho={r1:.2f} p={p1:.4f} (Holm {holm['O1']:.4f}); O2 rho={r2:.2f} p={p2:.4f} (Holm {holm['O2']:.4f}); n={len(ok)}")
