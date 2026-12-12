"""C1 runner: python -m datatomics.run_c1 --T 0.6 --seed 0 [--null] --epochs 20000 --out runs/c1"""
import argparse, json, os, time
from collections import Counter
import numpy as np
from datatomics.chem import Chem, clusters, ELEMENT_OF_BYTE


def census(c, prev_bonds):
    L = c.L
    root = clusters(c.G, c.BE, c.BS, L)
    bonds = c.bonds()
    occ = np.where(c.G >= 0)[0]
    members = {}
    for s in occ:
        members.setdefault(int(root[s]), []).append(int(s))
    # bonds per cluster (by root of the site holding the bond)
    nb = Counter(); ni = Counter(); nc = Counter(); stale = Counter()
    for arr, off in ((c.BE, 'E'), (c.BS, 'S')):
        for s in np.where(arr > 0)[0]:
            r = int(root[s]); nb[r] += 1
            if arr[s] >= 1.75: ni[r] += 1
            elif arr[s] <= 1.25: nc[r] += 1
            x, y = s % L, s // L
            t = y * L + (x + 1) % L if off == 'E' else ((y + 1) % L) * L + x
            if frozenset((int(c.ID[s]), int(c.ID[t]))) not in prev_bonds:
                stale[r] += 1        # bond newer than the previous measurement
    sizes = Counter(); kinds = Counter(); elem_cl = np.zeros(35, np.int64)
    persist_atoms = 0; big_atoms = 0
    for r, mem in members.items():
        n = len(mem); sizes[n] += 1
        if n < 2:
            continue
        els = sorted(int(ELEMENT_OF_BYTE[c.G[s]]) for s in mem)
        for e in els: elem_cl[e] += 1
        if n <= 12:      # kinds recorded for small clusters only (molecules, not tangles)
            kinds['%s|%d|%d|%d' % ('.'.join(map(str, els)), nb[r], ni[r], nc[r])] += n
        if n >= 3:
            big_atoms += n
            if stale[r] == 0:
                persist_atoms += n
    elem_all = np.bincount(ELEMENT_OF_BYTE[c.G[occ]], minlength=35)
    surv = (len(set(prev_bonds) & set(bonds)) / len(prev_bonds)) if prev_bonds else None
    rec = dict(n_atoms=len(occ), n_bonds=len(bonds),
               ionic=int(sum(1 for e in bonds.values() if e >= 1.75)),
               covalent=int(sum(1 for e in bonds.values() if e <= 1.25)),
               bond_survival=surv, P1=persist_atoms / len(occ), big_share=big_atoms / len(occ),
               max_cluster=max(sizes), sizes={str(k): v for k, v in sorted(sizes.items())},
               kinds=dict(kinds.most_common(200)), n_kinds=len(kinds),
               elem_clustered=elem_cl.tolist(), elem_all=elem_all.tolist())
    return rec, bonds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--T', type=float, default=0.6)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--null', action='store_true')
    ap.add_argument('--epochs', type=int, default=20000)
    ap.add_argument('--every', type=int, default=1000)
    ap.add_argument('--L', type=int, default=64)
    ap.add_argument('--out', default='runs/c1')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    name = '%s_T%s_s%d' % ('null' if a.null else 'spec', a.T, a.seed)
    c = Chem(L=a.L, T=a.T, specific=not a.null, seed=a.seed)
    path = os.path.join(a.out, name + '.jsonl')
    ones0 = int(sum(bin(int(b)).count('1') for b in c.G[c.G >= 0]))
    t0 = time.time(); prev = {}
    with open(path, 'w') as f:
        f.write(json.dumps(dict(params=c.params, f_null=c.f_null, E_null=c.E_null)) + '\n')
        tot = np.zeros(8, np.int64)
        for ep in range(1, a.epochs + 1):
            tot += c.step()
            if ep % a.every == 0:
                rec, prev = census(c, prev)
                ones = int(sum(bin(int(b)).count('1') for b in c.G[c.G >= 0]))
                rec.update(epoch=ep, conserved=ones == ones0, stats=tot.tolist(),
                           secs=round(time.time() - t0, 1))
                tot[:] = 0
                f.write(json.dumps(rec) + '\n'); f.flush()
    np.savez_compressed(os.path.join(a.out, name + '_final.npz'), G=c.G, ID=c.ID, BE=c.BE, BS=c.BS)


if __name__ == '__main__':
    main()
