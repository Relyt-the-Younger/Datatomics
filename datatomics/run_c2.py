"""C2 runner: python -m datatomics.run_c2 --arm V --T 0.6 --seed 0 --epochs 20000 --out runs/c2"""
import argparse, json, os, time
from collections import Counter
import numpy as np
from datatomics.chem import ELEMENT_OF_BYTE
from datatomics.chem2 import Chem2, clusters2


def census(c, prev_pairs):
    nA = len(c.B)
    root = clusters2(c.A, c.EBE, c.EBS, c.P, nA)
    pairs, ens = c.ext_bonds()
    used = c.free_valence()
    members = {}
    for a in range(nA):
        members.setdefault(int(root[a]), []).append(a)
    # bond counts per cluster
    nb = Counter(); ni = Counter(); nc = Counter(); new = Counter()
    for key, m in pairs.items():
        a = next(iter(key)); r = int(root[a]); nb[r] += m
        if key not in prev_pairs:
            new[r] += 1
    P = c.P
    for arr, dx, dy in ((c.EBE, 1, 0), (c.EBS, 0, 1)):
        for s in np.where(arr > 0)[0]:
            r = int(root[c.A[s]])
            if arr[s] >= 1.75: ni[r] += 1
            elif arr[s] <= 1.25: nc[r] += 1
    sizes = Counter(); kinds = Counter(); elem_cl = np.zeros(35, np.int64)
    persist = 0; big = 0
    for r, mem in members.items():
        n = len(mem); sizes[n] += 1
        if n < 2:
            continue
        els = sorted(int(ELEMENT_OF_BYTE[c.B[a]]) for a in mem)
        for e in els: elem_cl[e] += 1
        if n <= 12:
            kinds['%s|%d|%d|%d' % ('.'.join(map(str, els)), nb[r], ni[r], nc[r])] += n
        if n >= 3:
            big += n
            if new[r] == 0:
                persist += n
    elem_all = np.bincount(ELEMENT_OF_BYTE[c.B], minlength=35)
    ibe = (c.IB > 0).astype(int) * 0 + c.IB   # energies
    intrinsic = ibe.sum(1)
    closed = (used >= 2).all(1)
    # monomer enrichment by intrinsic binding energy bucket (noble-gas check)
    mono = np.array([sizes and len(members[int(root[a])]) == 1 for a in range(nA)])
    by_e = {}
    for e in np.unique(intrinsic):
        sel = intrinsic == e
        by_e[str(float(e))] = [int(sel.sum()), float(mono[sel].mean())]
    surv = (len(set(prev_pairs) & set(pairs)) / len(prev_pairs)) if prev_pairs else None
    rec = dict(n_atoms=nA, n_bonds=len(ens), ionic=int(sum(e >= 1.75 for e in ens)),
               covalent=int(sum(e <= 1.25 for e in ens)), int_bonds=int((c.IB > 0).sum()),
               bond_survival=surv, P1=persist / nA, big_share=big / nA,
               max_cluster=max(sizes), max_share=max(sizes) / nA,
               sizes={str(k): v for k, v in sorted(sizes.items())},
               kinds=dict(kinds.most_common(200)), n_kinds=len(kinds),
               closed_shell=float(closed.mean()), valence_used=float(used.mean() / 2),
               monomer_share=float(mono.mean()), mono_by_intrinsic=by_e,
               elem_clustered=elem_cl.tolist(), elem_all=elem_all.tolist())
    return rec, pairs, intrinsic


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--arm', default='V')
    ap.add_argument('--T', type=float, default=0.6)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--epochs', type=int, default=20000)
    ap.add_argument('--every', type=int, default=1000)
    ap.add_argument('--L', type=int, default=64)
    ap.add_argument('--out', default='runs/c2')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    name = '%s_T%s_s%d' % (a.arm, a.T, a.seed)
    c = Chem2(L=a.L, T=a.T, arm=a.arm, seed=a.seed)
    path = os.path.join(a.out, name + '.jsonl')
    ones0 = int(sum(bin(int(b)).count('1') for b in c.B))
    t0 = time.time(); prev = {}
    with open(path, 'w') as f:
        f.write(json.dumps(dict(params=c.params, f_null=c.f_null, E_null=c.E_null)) + '\n')
        tot = np.zeros(8, np.int64)
        last_sw = c.swaps.copy()
        for ep in range(1, a.epochs + 1):
            tot += c.step()
            if ep % a.every == 0:
                rec, prev, intrinsic = census(c, prev)
                sw = c.swaps - last_sw; last_sw = c.swaps.copy()
                # isomer lifetime proxy: internal swaps per atom per 1000 epochs, by intrinsic energy
                rec['swaps_by_intrinsic'] = {str(float(e)): float(sw[intrinsic == e].mean())
                                             for e in np.unique(intrinsic)}
                ones = int(sum(bin(int(b)).count('1') for b in c.B))
                rec.update(epoch=ep, conserved=ones == ones0, stats=tot.tolist(),
                           secs=round(time.time() - t0, 1))
                tot[:] = 0
                f.write(json.dumps(rec) + '\n'); f.flush()
    np.savez_compressed(os.path.join(a.out, name + '_final.npz'), B=c.B, AX=c.AX, AY=c.AY, IB=c.IB,
                        EBE=c.EBE, EBS=c.EBS)


if __name__ == '__main__':
    main()
