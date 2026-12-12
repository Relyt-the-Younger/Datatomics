import numpy as np
from datatomics.physics import run_strip, TAPE, STRIP
from datatomics import raf


def test_traced_matches_untraced():
    rng = np.random.default_rng(0)
    d = np.load('/mnt/project-files/datatomics2/soups/B_s1.final.npz')
    for k in range(300):
        if k % 2:
            s = rng.integers(0, 256, STRIP, dtype=np.uint8)
        else:
            a, b = rng.integers(0, len(d['tapes']), 2)
            s = np.concatenate([d['tapes'][a], d['tapes'][b]])
        s1, s2 = s.copy(), s.copy()
        p1 = np.array([40, 40], np.int64); p2 = p1.copy()
        cons = bool(k % 3)
        st1, _, _ = run_strip(s1, p1, cons, 8192)
        w = np.zeros((2, 2), np.int64)
        st2 = raf.run_strip_traced(s2, p2, cons, 8192, w)
        assert st1 == st2 and (s1 == s2).all() and (p1 == p2).all()


def test_max_raf_and_cores():
    # 1 makes itself; 2 and 3 make each other; 4 is made by 1 only; 5 needs 6 which nobody makes
    rx = [(0, 1, 1), (0, 2, 3), (0, 3, 2), (0, 4, 1), (0, 5, 6)]
    R = raf.max_raf(rx)
    assert set(R) == set(rx[:4])
    cs = raf.cores(R)
    sp = sorted(sorted(c['species']) for c in cs)
    assert sp == [[1], [2, 3]]
    reach1 = [c for c in cs if c['species'] == {1}][0]['reach']
    assert reach1 == {1, 4}


def test_sampler_leaves_soup_and_finds_copying():
    d = dict(np.load('/mnt/project-files/datatomics2/soups/fresh_mixed_s6_e8000.npz'))
    before = d['tapes'].copy()
    params = dict(W=128, H=128, radius=2, conserve=True, use_energy=True, width=16,
                  complement=False, mixed=False, cap=4096)
    ev = raf.sample_events(d, params, n_inter=2000, seed=1)
    assert (d['tapes'] == before).all()
    assert len(ev['old']) > 100
    out = raf.analyse(ev)
    assert out['raf_share'] > 0.2 and out['n_cores'] >= 1
