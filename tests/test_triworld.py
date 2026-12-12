import numpy as np
from datatomics.triworld import TWorld, turn_J, turn_K, swapc, rot, orbit_info, total_U


def test_turns_and_swaps():
    for v in range(9):
        assert turn_J(turn_J(v)) == v and turn_K(turn_K(v)) == v
        size, _ = orbit_info(v)
        seen = {v}; x = v
        for i in range(6):
            x = turn_J(x) if i % 2 == 0 else turn_K(x)
            seen.add(x)
        assert len(seen) == size
        for i, j in ((0, 1), (0, 2), (1, 2)):
            assert swapc(swapc(v, i, j), i, j) == v


def test_energy_formula_pair():
    # an up and a down triangle sharing the diagonal, with opposite bits on the shared corners, are
    # lower in U than the same two with matching bits
    w = TWorld(8, 0.0, 0.0, 0)
    w.UP[0] = 1 + 0b000            # all zeros
    w.DN[0] = 1 + 0b111            # all ones: shared corners opposite
    u_opp = total_U(w.UP, w.DN, 8)
    w.DN[0] = 1 + 0b000
    u_same = total_U(w.UP, w.DN, 8)
    assert u_opp < u_same


def _check(force):
    w = TWorld(32, 0.15, 0.25, 3, force=force)
    s = w.snapshot(); e0 = w.energy(); k0 = w.kinds(); o0 = w.ones()
    for _ in range(5):
        w.run(300)
        assert w.energy() == e0 and w.kinds() == k0 and w.ones() == o0
    w.rewind(1500)
    assert w.same(s)
    assert w.stats[3] > 0


def test_rewind_force():
    _check(True)


def test_rewind_null():
    _check(False)


def test_frozen_cold():
    w = TWorld(32, 0.2, 0.0, 4)
    s = w.snapshot(); w.run(400)
    assert w.stats[0] == 0 and w.same((s[0], s[1], s[2], w.t))
