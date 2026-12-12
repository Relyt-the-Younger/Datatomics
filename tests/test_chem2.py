import numpy as np
from datatomics.chem2 import Chem2, pface, DX, DY


def check(c, arm):
    P = c.P
    # atom cells consistent
    for a in range(len(c.B)):
        for k in range(4):
            cc = ((c.AY[a] + DY[k]) % P) * P + (c.AX[a] + DX[k]) % P
            assert c.A[cc] == a and c.K[cc] == k
    assert (c.A >= 0).sum() == 4 * len(c.B)
    for arr, dx, dy in ((c.EBE, 1, 0), (c.EBS, 0, 1)):
        for s in np.where(arr > 0)[0]:
            x, y = s % P, s // P
            t = ((y + dy) % P) * P + (x + dx) % P
            assert c.A[s] >= 0 and c.A[t] >= 0 and c.A[s] != c.A[t]
            if arm != 'N':
                assert pface(c.B[c.A[s]], c.K[s]) ^ pface(c.B[c.A[t]], c.K[t]) == 3
    for a in range(len(c.B)):
        for e in range(4):
            if c.IB[a, e] > 0:
                assert pface(c.B[a], e) ^ pface(c.B[a], (e + 1) % 4) == 3
    if arm != 'G':
        assert c.free_valence().max() <= 2


def ones(c):
    return int(sum(bin(int(b)).count('1') for b in c.B))


def test_invariants():
    for arm in ('V', 'G', 'N'):
        c = Chem2(L=16, T=0.6, arm=arm, r_pair=0.05, seed=2)
        o = ones(c)
        moved = 0
        for _ in range(150):
            moved += c.step()[3]
            check(c, arm)
        assert ones(c) == o and moved > 0


def test_noble_gas_inert():
    c = Chem2(L=8, T=0.05, arm='V', seed=0)
    c.B[:] = 0b00110011   # TL 00, TR 11, BR 00, BL 11: checkerboard
    for _ in range(20):
        c.step()
    assert (c.IB > 0).all()
    assert c.EBE.sum() == 0 and c.EBS.sum() == 0


def test_cold_bonds_and_valence_used():
    c = Chem2(L=16, T=0.3, arm='V', seed=1)
    for _ in range(100):
        c.step()
    assert c.EBE.sum() + c.EBS.sum() > 0


def test_valence_counts():
    c = Chem2(L=16, T=0.3, arm='V', seed=1)
    for _ in range(50):
        c.step()
    u = c.free_valence()
    assert u.max() == 2 and (u == 2).sum() > 0
    g = Chem2(L=16, T=0.3, arm='G', seed=1)
    for _ in range(50):
        g.step()
    assert g.free_valence().max() > 2
