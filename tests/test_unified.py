import numpy as np
from datatomics import unified as U


def energy_total(w):
    k = w.params['k']
    q = 8 - 2 * np.unpackbits(w.tapes, axis=1).reshape(len(w.tapes), U.TAPE, 8).sum(2).astype(np.int64)
    return k * int(np.abs(q).sum()) + int(w.store.sum())


def test_charge_values():
    assert U.charge(0x00) == 8 and U.charge(0xFF) == -8 and U.charge(ord('.')) == 0


def test_conservation_with_flux_and_noise():
    w = U.UWorld(W=16, H=16, rate=5e-3, mut_rate=1e-3, store0=200, seed=3)
    q0, o0 = U.total_charge(w.tapes, w.pool), U.total_ones(w.tapes, w.pool)
    for _ in range(30):
        w.step()
    assert U.total_charge(w.tapes, w.pool) == q0
    assert U.total_ones(w.tapes, w.pool) == o0


def test_energy_ledger_closed_system():
    # no flux, no noise, caps never reached: byte energy + stores + steps spent is constant
    w = U.UWorld(W=16, H=16, rate=0.0, mut_rate=0.0, store0=300, cap=10**9, act=16, seed=4)
    e0 = energy_total(w)
    spent = bath = 0
    for _ in range(20):
        st = w.step()
        spent += int(st[1]); bath += int(st[7])
    assert spent > 0 and bath > 0
    assert energy_total(w) + spent == e0 + bath


def test_binding_probability():
    assert U.bind_p(0, 0, 64.0) == 0.5
    assert U.bind_p(64, -64, 64.0) == 1.0
    assert U.bind_p(64, 64, 64.0) == 0.0


def test_uphill_write_needs_work():
    strip = np.full(U.STRIP, ord('.'), np.uint8)
    pool = np.array([100, 100], np.int64)
    s = np.array([0], np.int64)
    assert U.write_u(strip, 5, 0x00, pool, s, 1) == 0       # |q| 0 -> 8 costs 8, store empty
    s[0] = 8
    assert U.write_u(strip, 5, 0x00, pool, s, 1) == 1 and s[0] == 0
    assert U.write_u(strip, 5, ord('.'), pool, s, 1) == 1 and s[0] == 8   # downhill releases


def test_sampler_u_leaves_world_unchanged():
    from datatomics import raf
    w = U.UWorld(W=32, H=32, rate=1e-2, k=64, act=128, seed=2)
    for _ in range(5):
        w.step()
    t, st = w.tapes.copy(), w.store.copy()
    ev = U.sample_events_u(w, n_inter=500, seed=1)
    assert (w.tapes == t).all() and (w.store == st).all() and len(ev['old']) > 0
    raf.analyse(ev, by='cluster')
