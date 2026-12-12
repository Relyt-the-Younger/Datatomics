"""C2 analysis per results/C2_PREREGISTRATION.md (compares with C1 records in results/c1)."""
import glob, json, sys, itertools
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import mannwhitneyu

d = sys.argv[1] if len(sys.argv) > 1 else 'runs/c2'


def load(pattern, key):
    runs = defaultdict(dict)
    for p in sorted(glob.glob(pattern)):
        lines = [json.loads(l) for l in open(p) if l.strip()]
        recs = [r for r in lines[1:] if 'epoch' in r]
        if not recs or recs[-1]['epoch'] < 20000:
            continue
        prm = lines[0]['params']
        runs[(prm['T'], key(prm))][prm['seed']] = recs
    return runs

c2 = load(d + '/*.jsonl', lambda p: p['arm'])
c1 = load('results/c1/*.jsonl', lambda p: 'C1' if p['specific'] else 'C1null')
print('C2 complete', sum(len(v) for v in c2.values()), 'of 72 | conserved',
      all(r['conserved'] for v in c2.values() for rs in v.values() for r in rs))

def m5(rs, k):
    return float(np.mean([r[k] for r in rs[-5:]]))

def tops(rs):
    k = Counter()
    for r in rs[-5:]:
        k.update(r['kinds'])
    tot = sum(k.values()); acc = 0; n = 0
    for _, m in k.most_common():
        acc += m; n += 1
        if acc >= 0.9 * tot:
            break
    return n, set(x for x, _ in k.most_common(20))

def jacc(v):
    ts = [tops(rs)[1] for rs in v.values()]
    return [len(a & b) / max(1, len(a | b)) for a, b in itertools.combinations(ts, 2)]

Ts = sorted({t for t, _ in c2})
p1 = []; p2 = []; p3 = []
for T in Ts:
    P1 = {}; J = {}
    for arm, src in (('V', c2), ('G', c2), ('N', c2), ('C1', c1)):
        v = src.get((T, arm), {})
        if not v:
            continue
        P1[arm] = [m5(rs, 'P1') for rs in v.values()]
        J[arm] = jacc(v)
        ms = [m5(rs, 'max_share') if 'max_share' in rs[-1] else m5(rs, 'max_cluster') / rs[-1]['n_atoms'] for rs in v.values()]
        frozen = sum(x > 0.5 for x in ms)
        extra = ''
        if arm != 'C1':
            extra = ' closed %.3f valence_used %.2f mono %.3f' % (
                np.mean([m5(rs, 'closed_shell') for rs in v.values()]),
                np.mean([m5(rs, 'valence_used') for rs in v.values()]),
                np.mean([m5(rs, 'monomer_share') for rs in v.values()]))
        print(f"T={T} {arm:2s} n={len(v)} P1 {np.mean(P1[arm]):.4f} survival {np.mean([m5(rs,'bond_survival') for rs in v.values()]):.2f} "
              f"in>=3 {np.mean([m5(rs,'big_share') for rs in v.values()]):.2f} maxshare {np.mean(ms):.2f} frozen {frozen}/{len(v)} "
              f"kinds90 {np.mean([tops(rs)[0] for rs in v.values()]):.0f} jaccard {np.mean(J[arm]) if J[arm] else float('nan'):.3f}{extra}")
        if arm == 'V' and T == 0.3:
            P3V = ms
        if arm in ('G', 'C1') and T == 0.3:
            p3.append((arm, ms))
    for other in ('N', 'G'):
        if 'V' in P1 and other in P1:
            p1.append((f'P1 T={T} V>{other}', mannwhitneyu(P1['V'], P1[other], alternative='greater').pvalue))
    for other in ('N', 'C1'):
        if J.get('V') and J.get(other):
            p2.append((f'P2 T={T} V>{other}', mannwhitneyu(J['V'], J[other], alternative='greater').pvalue))
    if 'V' in J and J['V']:
        print(f"   P2 candidate table at T={T}: V jaccard {np.mean(J['V']):.3f} (need >= 0.3 and >= 2x N {np.mean(J.get('N',[0])):.3f})")

def holm(tests, label):
    m = len(tests)
    for i, (name, p) in enumerate(sorted(tests, key=lambda x: x[1])):
        print(f'{label} {name} p={p:.4g} Holm {min(1, p * (m - i)):.4g}')
holm(p1, '')
holm([t for t in p2 if 'V>N' in t[0]], '')
for name, p in p2:
    if 'C1' in name:
        print(f'{name} p={p:.4g}')
for arm, ms in p3:
    try:
        print(f'P3 T=0.3 maxshare V<{arm} p={mannwhitneyu(P3V, ms, alternative="less").pvalue:.4g}')
    except NameError:
        pass
# mechanism checks
for T in Ts:
    for arm in ('V', 'N'):
        v = c2.get((T, arm), {})
        if not v:
            continue
        mono = defaultdict(list); sw = defaultdict(list)
        for rs in v.values():
            for k, (n, f) in rs[-1]['mono_by_intrinsic'].items():
                mono[float(k)].append(f)
            for r in rs[-5:]:
                for k, s in r['swaps_by_intrinsic'].items():
                    sw[float(k)].append(s)
        print(f'T={T} {arm} monomer share by intrinsic E:', {k: round(np.mean(x), 2) for k, x in sorted(mono.items())})
        print(f'T={T} {arm} internal swaps/atom/1000 by intrinsic E:', {k: round(np.mean(x), 2) for k, x in sorted(sw.items())})
