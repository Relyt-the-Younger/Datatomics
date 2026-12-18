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
    w = TWorld(8, 0.0, 0.0, 0, rule='corner')
    w.UP[0] = 1 + 0b000            # all zeros
    w.DN[0] = 1 + 0b111            # all ones: shared corners opposite
    u_opp = total_U(w.UP, w.DN, 8)
    w.DN[0] = 1 + 0b000
    u_same = total_U(w.UP, w.DN, 8)
    assert u_opp < u_same


def _check(force):
    w = TWorld(32, 0.15, 0.25, 3, force=force, rule='corner')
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
    w = TWorld(32, 0.2, 0.0, 4, rule='corner')
    s = w.snapshot(); w.run(400)
    assert w.stats[0] == 0 and w.same((s[0], s[1], s[2], w.t))


def test_rewind_edge_rule():
    w = TWorld(32, 0.15, 0.25, 5, rule='edge')
    assert w.force == 2
    s = w.snapshot(); e0 = w.energy(); k0 = w.kinds()
    for _ in range(5):
        w.run(300)
        assert w.energy() == e0 and w.kinds() == k0
    w.rewind(1500)
    assert w.same(s)


def test_edge_rule_tet_net_fully_bound():
    from datatomics.triworld import total_U_edge
    w = TWorld(8, 0.0, 0.0, 0, rule='edge')
    # centre down(2,2) all ones; ups (2,2), (3,2), (2,3) all zeros: six opposite contacts
    w.DN[2 * 8 + 2] = 1 + 0b111
    for x, y in ((2, 2), (3, 2), (2, 3)):
        w.UP[y * 8 + x] = 1 + 0b000
    assert total_U_edge(w.UP, w.DN, 8) == -6


def test_rewind_core_rules():
    for rule in ('core1', 'core3'):
        w = TWorld(32, 0.3, 0.25, 7, rule=rule)
        s = w.snapshot(); e0 = w.energy()
        w.run(3000)
        assert w.energy() == e0
        w.rewind(3000)
        assert w.same(s)


def test_core_term_neutral_split():
    # a full hexagon whose six centre bits read 0,0,0,1,1,1 around the ring: point contacts sum to -5
    from datatomics.triworld import core_term
    L = 8; w = TWorld(L, 0.0, 0.0, 0, rule='core1'); X, Y = 3, 3
    # (array, x, y, corner at centre) in cyclic order
    spots = [(w.UP, X, Y, 0), (w.DN, X - 1, Y, 2), (w.UP, X - 1, Y, 1), (w.DN, X - 1, Y - 1, 0),
             (w.UP, X, Y - 1, 2), (w.DN, X, Y - 1, 1)]
    for k, (arr, x, y, c) in enumerate(spots):
        arr[y * L + x] = 1 + ((1 << c) if k >= 3 else 0)
    assert core_term(w.UP, w.DN, L, X, Y) == -5


def test_rewind_sat_rules():
    for rule in ('sat', 'satcore'):
        w = TWorld(32, 0.25, 0.25, 11, rule=rule)
        s = w.snapshot(); e0 = w.energy()
        w.run(2000)
        assert w.energy() == e0
        w.rewind(2000)
        assert w.same(s)


def test_sat_closed_ring_rim_off():
    # a neutral closed ring plus one outside digiton on a rim edge: the rim contact does not count
    from datatomics.triworld import total_U_sat, total_U_edge
    L = 8; w = TWorld(L, 0.0, 0.0, 0, rule='sat'); X, Y = 3, 3
    spots = [(w.UP, X, Y, 0), (w.DN, X - 1, Y, 2), (w.UP, X - 1, Y, 1), (w.DN, X - 1, Y - 1, 0),
             (w.UP, X, Y - 1, 2), (w.DN, X, Y - 1, 1)]
    for k, (arr, x, y, c) in enumerate(spots):
        arr[y * L + x] = 1 + ((1 << c) if k % 2 else 0)
    u_ring = total_U_sat(w.UP, w.DN, L, 0)
    assert u_ring == total_U_edge(w.UP, w.DN, L)
    w.DN[Y * L + X] = 1          # outer neighbour of up(X, Y)
    assert total_U_sat(w.UP, w.DN, L, 0) == u_ring
    assert total_U_edge(w.UP, w.DN, L) != u_ring


def test_gen_reproduces_sat_and_satcore():
    for rule, prm in (('sat', (0, 1, 1, 1)), ('satcore', (3, 1, 1, 1))):
        a = TWorld(32, 0.15, 0.1, 21, rule=rule)
        b = TWorld(32, 0.15, 0.1, 21, rule='gen', prm=prm)
        a.run(3000); b.run(3000)
        assert a.same(b.snapshot()) and a.U() == b.U()


def test_rewind_gen_variants_and_pair():
    for rule, prm in (('gen', (2, 0, 0, 1)), ('gen', (5, 2, 1, 0)), ('pair', (0, 0, 0, 0))):
        w = TWorld(32, 0.25, 0.25, 13, rule=rule, prm=prm)
        s = w.snapshot(); e0 = w.energy()
        w.run(2000)
        assert w.energy() == e0
        w.rewind(2000)
        assert w.same(s)


def test_rewind_lean_and_paircore():
    for rule, prm in (('lean', (0, 0, 0, 0)), ('paircore', (3, 0, 0, 0))):
        w = TWorld(32, 0.25, 0.25, 17, rule=rule, prm=prm)
        s = w.snapshot(); e0 = w.energy()
        w.run(2000)
        assert w.energy() == e0
        w.rewind(2000)
        assert w.same(s)
