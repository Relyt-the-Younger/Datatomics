import numpy as np
from datatomics import unified2 as H
from datatomics import raf


def energy(w):
    return int(w.params['e_hot']) * int(w.hot.sum()) + int(w.store.sum())


def test_conservation_and_hot_bounds():
    w = H.HWorld(W=16, H=16, rate=0.2, mut_rate=1e-3, seed=3)
    q0, o0 = H.total_charge(w.tapes, w.pool), H.total_ones(w.tapes, w.pool)
    for _ in range(30):
        w.step()
        assert (w.hot >= 0).all() and (w.hot <= w.pool).all() and (w.pool >= 0).all()
    assert H.total_charge(w.tapes, w.pool) == q0 and H.total_ones(w.tapes, w.pool) == o0


def test_energy_ledger():
    w = H.HWorld(W=16, H=16, rate=0.1, cool=0.05, mut_rate=1e-3, cap=10**9, seed=4)
    e0 = energy(w)
    inflow = 0
    for _ in range(25):
        st = w.step()
        e = int(w.params['e_hot'])
        inflow += e * int(st[3]) - e * int(st[4]) - e * int(st[5]) - int(st[1]) + int(st[6])
    assert int(st[1]) > 0
    assert energy(w) == e0 + inflow


def test_writes_draw_hot_bits_first():
    strip = np.zeros(128, np.uint8)
    pool = np.array([10, 10], np.int64); hot = np.array([0, 5], np.int64); s = np.array([0], np.int64)
    assert H.write_h(strip, 3, 0x0F, pool, hot, s, 16) == 1     # four 0->1 flips draw four hot 1s
    assert s[0] == 64 and hot[1] == 1 and pool[1] == 6 and pool[0] == 14


def test_sampler_h():
    w = H.HWorld(W=32, H=32, seed=2)
    for _ in range(5):
        w.step()
    t = w.tapes.copy()
    ev = H.sample_events_h(w, 500, seed=1)
    assert (w.tapes == t).all() and len(ev['old']) > 0
    raf.analyse(ev, by='cluster')
