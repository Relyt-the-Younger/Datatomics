import numpy as np
from datatomics.boundworld import BWorld, turn_J, turn_K, rotc, orbit_info, byte_to_cell


def test_turns():
    rng = np.random.default_rng(0)
    for C in list(rng.integers(0, 4096, 500)) + [0, byte_to_cell(0x33)]:
        C = int(C)
        for f in (turn_J, turn_K):
            assert f(f(C)) == C
        size, _ = orbit_info(C)
        seen = {C}; x = C
        for i in range(8):
            x = turn_J(x) if i % 2 == 0 else turn_K(x)
            seen.add(x)
        assert len(seen) == size


def _check(**kw):
    w = BWorld(**kw)
    s = w.snapshot(); e0 = w.energy(); d0 = w.digiton_counts()
    for _ in range(5):
        w.run(200)
        assert w.energy() == e0
        assert w.digiton_counts() == d0
    w.rewind(1000)
    assert w.same(s)
    return w


def test_rewind_modes():
    for mode in ('none', 'flat', 'comp'):
        w = _check(L=32, mode=mode, atoms=0.15, loose=0.05, field=0.25, seed=1)
        assert w.stats[3] > 0   # hops happened


def test_frozen_without_field():
    w = BWorld(L=32, mode='flat', atoms=0.2, loose=0.05, field=0.0, seed=2)
    s = w.snapshot(); w.run(500)
    assert w.stats[0] == 0 and np.array_equal(w.C, s[0])
