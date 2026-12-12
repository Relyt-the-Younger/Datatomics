"""C1 analysis per results/C1_PREREGISTRATION.md."""
import glob, json, sys, itertools
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import mannwhitneyu
from datatomics.chem import ELEMENT_NAMES

d = sys.argv[1] if len(sys.argv) > 1 else 'runs/c1'
runs = defaultdict(dict)
for p in sorted(glob.glob(d + '/*.jsonl')):
    lines = [json.loads(l) for l in open(p) if l.strip()]
    recs = [r for r in lines[1:] if 'epoch' in r]
    if not recs or recs[-1]['epoch'] < 20000:
        continue
    prm = lines[0]['params']
    runs[(prm['T'], prm['specific'])][prm['seed']] = recs
print('complete', sum(len(v) for v in runs.values()), 'of 48 | conserved',
      all(r['conserved'] for v in runs.values() for rs in v.values() for r in rs))

def last5(rs, key):
    return float(np.mean([r[key] for r in rs[-5:]]))

def kinds90(rs):
    k = Counter()
    for r in rs[-5:]:
        k.update(r['kinds'])
    tot = sum(k.values()); acc = 0; n = 0
    for _, m in k.most_common():
        acc += m; n += 1
        if acc >= 0.9 * tot:
            break
    return n, [x for x, _ in k.most_common(20)]

ps = []
for T in sorted({t for t, _ in runs}):
    out = {}
    for sp in (True, False):
        v = runs.get((T, sp), {})
        if not v:
            continue
        P1 = [last5(rs, 'P1') for rs in v.values()]
        surv = [last5(rs, 'bond_survival') for rs in v.values()]
        big = [last5(rs, 'big_share') for rs in v.values()]
        mx = [last5(rs, 'max_cluster') for rs in v.values()]
        ion = [last5(rs, 'ionic') / max(1, last5(rs, 'n_bonds')) for rs in v.values()]
        nb = [last5(rs, 'n_bonds') for rs in v.values()]
        k90, tops = zip(*[kinds90(rs) for rs in v.values()])
        jac = [len(set(a) & set(b)) / max(1, len(set(a) | set(b))) for a, b in itertools.combinations(tops, 2)]
        out[sp] = P1
        print(f"T={T} {'spec' if sp else 'null'} n={len(v)} P1 {np.mean(P1):.3f} survival {np.mean(surv):.3f} "
              f"in>=3 {np.mean(big):.2f} max {np.mean(mx):.0f} bonds {np.mean(nb):.0f} ionic {np.mean(ion):.2f} "
              f"kinds90 {np.mean(k90):.0f} jaccard {np.mean(jac) if jac else float('nan'):.2f}")
        if sp:
            agg = Counter()
            for t in tops:
                agg.update(t)
            print('   recurrent kinds:', [(k, c) for k, c in agg.most_common(6)])
    if True in out and False in out:
        p = mannwhitneyu(out[True], out[False], alternative='greater').pvalue
        ps.append((T, p))
m = len(ps)
for i, (T, p) in enumerate(sorted(ps, key=lambda x: x[1])):
    print(f'P1 T={T} p={p:.4g} Holm {min(1, p * (m - i)):.4g}')
# element enrichment in clusters (specific, all T pooled, last record)
for T in sorted({t for t, _ in runs}):
    ec = np.zeros(35); ea = np.zeros(35)
    for rs in runs.get((T, True), {}).values():
        ec += rs[-1]['elem_clustered']; ea += rs[-1]['elem_all']
    if ea.sum():
        enr = (ec / ec.sum()) / np.maximum(ea / ea.sum(), 1e-9)
        o = np.argsort(enr)
        f = lambda i: '%s(q%+d)%.2f' % (''.join(map(str, ELEMENT_NAMES[i])), 2 * (ELEMENT_NAMES[i][0] - ELEMENT_NAMES[i][3]), enr[i])
        print(f'T={T} enriched:', [f(i) for i in o[::-1][:5]], 'depleted:', [f(i) for i in o[:5]])
