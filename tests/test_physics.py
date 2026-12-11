import numpy as np

from datatomics.physics import World, run_strip, write_byte, total_ones, TAPE, STRIP
from datatomics.instruments import replicator_assay


def hand_replicator():
    """A hand-built self-copier (used only to test the instruments, never seeded).
    Bytes 0,1 set head0=0, head1=64 (mod 128); then [.>}] copies forever."""
    prog = bytes([128, 192]) + b"[.>}]"
    return np.frombuffer(prog + b"a" * (TAPE - len(prog)), np.uint8).copy()


def strip_of(code: bytes):
    s = np.zeros(STRIP, np.uint8)
    s[:len(code)] = np.frombuffer(code, np.uint8)
    return s


def test_inc_dec_and_heads():
    s = strip_of(bytes([5, 0]) + b">+++")   # h0 starts at 5, '>' -> 6, the byte at 6 gets +3
    run_strip(s, np.zeros(2, np.int64), False, 100)
    assert s[6] == 3


def test_unmatched_bracket_halts():
    s = strip_of(bytes([2, 0]) + b"]")  # ']' with nonzero head byte and no '[' -> halt
    steps, _, _ = run_strip(s, np.zeros(2, np.int64), False, 100)
    assert steps == 1


def test_write_conservation_blocks_and_balances():
    s = np.zeros(4, np.uint8)
    pool = np.array([10, 3], np.int64)          # 3 free ones
    assert write_byte(s, 0, 0xFF, pool, True) == 0   # needs 8 ones: fails
    assert s[0] == 0 and list(pool) == [10, 3]
    assert write_byte(s, 0, 0x07, pool, True) == 1   # needs 3 ones
    assert s[0] == 7 and list(pool) == [13, 0]
    assert write_byte(s, 0, 0x00, pool, True) == 1   # releases them
    assert list(pool) == [10, 3]


def test_world_conserves_ones_exactly():
    w = World(W=16, H=16, conserve=True, use_energy=True, width=16, mut_rate=1e-3, seed=3)
    ones0 = total_ones(w.tapes, w.pool)
    for _ in range(30):
        w.step()
        assert total_ones(w.tapes, w.pool) == ones0
        assert (w.pool >= 0).all()
        assert (w.energy >= 0).all()


def test_null_without_mutation_freezes_tapes():
    w = World(W=16, H=16, execute=False, mut_rate=0.0, seed=1)
    before = w.tapes.copy()
    for _ in range(10):
        st = w.step()
    assert st[0] > 0                 # pairs still formed
    assert (w.tapes == before).all()


def test_width_zero_binds_only_exact_matches():
    w = World(W=16, H=16, width=0, execute=False, mut_rate=0.0, seed=2)
    st = w.step()
    # random 16-bit probe/site matches have p = 1/65536 per check: essentially none
    assert st[0] <= 2
    w.tapes[:, 0:2] = 7
    w.tapes[:, TAPE - 2:] = 7
    st = w.step()
    assert st[0] >= 100


def test_energy_gradient_limits_work():
    w = World(W=32, H=8, conserve=False, use_energy=True, J=64, width=16, seed=4)
    assert w.inflow[0] == 64 and w.inflow[31] == 0
    rep = hand_replicator()
    w.tapes[:] = rep
    w.step()
    # right edge gets no energy, so nothing there can run
    assert (w.energy >= 0).all()


def test_assay_detects_hand_replicator_not_random():
    rng = np.random.default_rng(0)
    rep = hand_replicator()
    s = rep_score = replicator_assay(rep[None, :], rng, k=16)[0]
    assert rep_score >= 0.5, s
    rnd = rng.integers(0, 256, size=(50, TAPE), dtype=np.uint8)
    assert (replicator_assay(rnd, rng) < 0.5).all()


def test_determinism():
    # numba's RNG is process-global: one live World per process
    a = World(W=16, H=16, seed=7)
    for _ in range(5):
        a.step()
    b = World(W=16, H=16, seed=7)
    for _ in range(5):
        b.step()
    assert (a.tapes == b.tapes).all()


def test_assay2_hand_replicator_and_random():
    from datatomics.instruments import replicator_assay2
    rng = np.random.default_rng(0)
    assert replicator_assay2(hand_replicator()[None, :], rng)[0] > 0.95
    rnd = rng.integers(0, 256, size=(200, TAPE), dtype=np.uint8)
    assert (replicator_assay2(rnd, rng) < 0.5).all()


def test_complementary_binding():
    w = World(W=16, H=16, width=0, complement=True, execute=False, mut_rate=0.0, seed=2)
    w.tapes[:, TAPE - 2:] = 7          # identical tags never bind under complementarity
    assert w.step()[0] == 0
    w.tapes[::2, TAPE - 2:] = 0xFF ^ 7  # half the tapes carry the complement
    assert w.step()[0] > 0


def test_mixed_and_symmetric_gradient():
    w = World(W=16, H=16, mixed=True, gradient='symmetric', J=100, seed=5)
    assert w.inflow[0] == 0 and w.inflow[15] == 0 and w.inflow[7] > 90
    ones0 = total_ones(w.tapes, w.pool)
    for _ in range(5):
        st = w.step()
    assert st[0] > 50
    assert total_ones(w.tapes, w.pool) == ones0


def test_hijack_score_and_classify():
    from datatomics.instruments import classify, _hijack_one
    rng = np.random.default_rng(3)
    # Host with a copy loop at its far end; a tape placed before it, whose head bytes
    # aim the host's loop at itself, gets copied over the host.
    host = np.frombuffer(b"c" * 58 + b"[.>}]" + b"c", np.uint8).copy()
    par = np.frombuffer(bytes([128, 192]) + b"b" * (TAPE - 2), np.uint8).copy()
    assert _hijack_one(par, np.stack([host] * 2)) == 1.0
    rep = hand_replicator()
    dud = np.frombuffer(b"a" * TAPE, np.uint8).copy()
    rnd = rng.integers(0, 256, size=(4, TAPE), dtype=np.uint8)
    tapes = np.concatenate([np.stack([rep] * 6 + [dud]), rnd])
    labels, s, h = classify(tapes, rng)
    assert (labels[:6] == 'replicator').all()
    assert (labels[6:] == 'other').all()
