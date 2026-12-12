import numpy as np
from datatomics.chem import Chem, face, ELEMENT_OF_BYTE, ELEMENT_NAMES


def ones(c):
    g = c.G[c.G >= 0]
    return int(sum(bin(int(b)).count("1") for b in g))


def check_bonds(c, specific=True):
    L = c.L
    for s in range(L * L):
        x, y = s % L, s // L
        for arr, t, ks, kt in ((c.BE, y * L + (x + 1) % L, 1, 3), (c.BS, ((y + 1) % L) * L + x, 2, 0)):
            if arr[s] > 0:
                assert c.G[s] >= 0 and c.G[t] >= 0
                if specific:
                    assert face(c.G[s], ks) ^ face(c.G[t], kt) == 3


def test_elements():
    assert len(set(ELEMENT_OF_BYTE)) == 35
    assert ELEMENT_NAMES[ELEMENT_OF_BYTE[0x00]] == (4, 0, 0, 0)
    assert ELEMENT_NAMES[ELEMENT_OF_BYTE[0xFF]] == (0, 0, 0, 4)
    assert ELEMENT_NAMES[ELEMENT_OF_BYTE[0b01100011]] == (1, 1, 1, 1)


def test_conservation_and_bonds():
    for specific in (True, False):
        c = Chem(L=24, density=0.5, T=0.6, specific=specific, r_pair=0.05, seed=3)
        n0, o0 = (c.G >= 0).sum(), ones(c)
        ids0 = sorted(c.ID[c.ID >= 0])
        for _ in range(200):
            c.step()
            check_bonds(c, specific)
        assert (c.G >= 0).sum() == n0 and ones(c) == o0
        assert sorted(c.ID[c.ID >= 0]) == ids0
        assert ((c.ID >= 0) == (c.G >= 0)).all()


def test_bonds_survive_motion_cold():
    c = Chem(L=24, density=0.3, T=0.05, seed=1)
    for _ in range(50):
        c.step()
    b1 = c.bonds()
    st = c.step()
    b2 = c.bonds()
    assert st[2] > 0                        # something moved
    assert set(b1) <= set(b2)               # no bond lost at T=0.05 (exp(-20) breaking)
