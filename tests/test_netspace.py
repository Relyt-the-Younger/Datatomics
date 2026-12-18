import numpy as np

from datatomics.netspace import NetWorld, random_connected
from datatomics.netmeasure import adjacency_lists, ball_growth, spectral

ARMS = [dict(c=1, g=0, h=0), dict(c=1, g=1, k0=6, h=0), dict(c=1, g=1, k0=6, h=1, t0=2),
        dict(c=1, g=1, k0=6, h=1, t0=2, f=2)]


def _world(arm, N=300, mean_deg=6, q=6, seed=2):
    rng = np.random.default_rng(seed)
    return NetWorld(N, random_connected(N, mean_deg, rng), np.full(N, q), seed=seed, **arm)


def test_exact_rewind_and_conservation():
    for arm in ARMS:
        w = _world(arm)
        st = w.state(); E0 = w.total_energy()
        w.run(300_000)
        assert w.total_energy() == E0
        assert w.connected()
        assert w.stats[0] + w.stats[1] > 100          # rewires really happened
        w.rewind(300_000)
        assert w.same_state(st)


def test_each_step_is_an_involution():
    w = _world(ARMS[2], N=60, mean_deg=5, q=20)
    for s in range(2000):
        st = w.state()
        w.run(1)
        # applying the same step to the new state undoes it
        from datatomics.netspace import run_steps
        run_steps(w.nbr, w.deg, w.q, w.seed, w.s - 1, w.s, w.p_rewire, w.c, w.g, w.k0, w.h, w.t0, w.f,
                  w.qmax, w.stats)
        assert np.array_equal(w.nbr, st[0]) and np.array_equal(w.q, st[2])
        w.run(1)


def test_space_never_tears_when_cold():
    # zero quanta: only energy-releasing rewires happen, and the graph must stay in one piece
    w = _world(ARMS[1], q=0)
    w.run(200_000)
    assert w.connected()
    assert (w.q >= 0).all()


def _tri(L):
    E = []
    for y in range(L):
        for x in range(L):
            for dx, dy in ((1, 0), (0, 1), (1, -1)):
                E.append((y * L + x, ((y + dy) % L) * L + (x + dx) % L))
    return E


def test_dimension_measures_on_known_lattices():
    rng = np.random.default_rng(0)
    w = NetWorld(70 * 70, _tri(70), np.zeros(4900))
    adj = adjacency_lists(w)
    assert abs(ball_growth(adj, rng, 24)['dim'] - 2) < 0.15
    assert abs(spectral(adj, rng, 6)['dim'] - 2) < 0.15
    # a dense random graph has no usable ball-growth window
    r = NetWorld(3000, random_connected(3000, 8, rng), np.zeros(3000))
    assert ball_growth(adjacency_lists(r), rng, 16)['dim'] is None


def test_slide_rewind_conservation_and_unjam():
    arm = dict(c=1, g=1, k0=6, h=1, t0=2, f=2, p_slide=0.5)
    w = _world(arm, N=300, mean_deg=6, q=8)
    st = w.state(); E0 = w.total_energy()
    w.run(300_000)
    assert w.total_energy() == E0 and w.connected()
    w.rewind(300_000)
    assert w.same_state(st)
    # single-step involution with slides on
    w = _world(arm, N=60, mean_deg=5, q=20)
    from datatomics.netspace import run_steps
    for s in range(3000):
        st = w.state()
        w.run(1)
        run_steps(w.nbr, w.deg, w.q, w.seed, w.s - 1, w.s, w.p_rewire, w.c, w.g, w.k0, w.h, w.t0, w.f,
                  w.qmax, w.stats, w.p_slide)
        assert np.array_equal(w.nbr, st[0]) and np.array_equal(w.q, st[2])
        w.run(1)
