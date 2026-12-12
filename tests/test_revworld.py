import numpy as np
from datatomics.revworld import World, turn_J, turn_K, rot_cw, orbit_info


def test_turns_are_involutions_and_rotations():
    for b in range(256):
        for f in (turn_J, turn_K):
            r = f(b)
            assert f(r) == b
            assert r in (b, rot_cw(b), rot_cw(rot_cw(rot_cw(b))))
    # J then K walks every size-4 orbit
    for b in range(256):
        size, _ = orbit_info(b)
        seen = {b}
        x = b
        for i in range(8):
            x = turn_J(x) if i % 2 == 0 else turn_K(x)
            seen.add(x)
        assert len(seen) == size


def _rewind_check(**kw):
    w = World(**kw)
    s = w.snapshot()
    q0 = w.quanta(); c0 = w.charge(); e0 = w.energy()
    w.run(500)
    assert w.quanta() == q0 or kw.get('bonds')
    assert w.charge() == c0
    assert w.energy() == e0
    w.rewind(500)
    assert w.same(s)
    return w


def test_rewind_field_only():
    _rewind_check(L=32, field_density=0.3, seed=1)


def test_rewind_fixed_matter():
    _rewind_check(L=32, matter_density=0.3, field_density=0.3, seed=2, move_matter=False)


def test_rewind_moving_matter():
    w = _rewind_check(L=32, matter_density=0.3, field_density=0.3, seed=3)
    assert w.stats[0] > 0


def test_rewind_with_bonds_and_energy_conserved():
    w = _rewind_check(L=32, matter_density=0.5, field_density=0.2, seed=4, bonds=True)
    assert w.stats[2] > 0   # some quanta exchanged with bonds


def test_tick_untick_match_run():
    w = World(L=16, matter_density=0.4, field_density=0.3, seed=5, bonds=True)
    s = w.snapshot()
    for _ in range(37):
        w.tick()
    w.rewind(37)
    assert w.same(s)


def test_momentum_conserved_in_vacuum():
    w = World(L=32, field_density=0.3, seed=6)
    p0 = w.momentum()
    for _ in range(200):
        w.tick()
        assert w.momentum() == p0


def test_frozen_when_cold():
    w = World(L=32, matter_density=0.4, field_density=0.0, seed=7)
    s = w.snapshot()
    w.run(300)
    assert w.stats[0] == 0
    assert np.array_equal(w.M, s[1]) and np.array_equal(w.O, s[0])


def test_rewind_scatter_mode_with_bonds():
    _rewind_check(L=32, matter_density=0.4, field_density=0.3, seed=8, bonds=True, scatter=True)
