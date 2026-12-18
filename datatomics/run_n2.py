"""N2: the bare-space kill test. Pre-registration: results/N2_PREREGISTRATION.md. Records: results/n2/.

Each world: random connected start (mean 8 links per place, no geometry), total energy 40 quanta per
place, then a cooling leg: blocks of B sweeps (1 sweep = N steps); after each block every store loses
floor(drain * q + uniform) quanta (the sink; the amounts are kept on a tape so the reheat leg can return them).
Snapshot every 10 blocks. Stops when the store temperature is below 0.15 at a snapshot (amendment 3), or after
MAX_BLOCKS (1500). Optional reheat leg: return the tape in reverse order, one block's worth per block.
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from datatomics.netspace import NetWorld, random_connected, store_temperature
from datatomics.netmeasure import summary, manifold_fraction

ARMS = {
    'A': dict(c=1, g=0, h=0, f=0),
    'B': dict(c=1, g=1, k0=6, h=0, f=0),
    'C': dict(c=1, g=1, k0=6, h=1, t0=2, f=0),
    'D': dict(c=1, g=1, k0=6, h=1, t0=2, f=2),
}
OUT = os.environ.get('N2_OUT', 'results/n2')
MAX_BLOCKS = 1500


def snap(w, rng, block, leg, full=False):
    s = summary(w, rng, 64 if full else 32, 16 if full else 8)
    rec = dict(leg=leg, block=block, T=store_temperature(w.q), U_per=w.U() / w.N,
               mean_deg=s['mean_deg'], max_deg=s['max_deg'], deg_sd=s['deg_sd'], at_cap=s['at_cap'],
               mean_tri=s['mean_tri'], no_tri=s['frac_link_no_tri'], tets=w.n_tetrahedra(),
               manifold=manifold_fraction(w), d_ball=s['d_ball'], d_ball_window=s['d_ball_window'],
               d_spec=s['d_spec'], d_spec_window=s['d_spec_window'], diameter=s['diameter'])
    if full:
        rec.update(Nr=s['Nr'], ball_slope=s['ball_slope'], walk_t=s['walk_t'], walk_P=s['walk_P'])
    return rec


def run_world(task):
    name = task['name']
    path = f'{OUT}/{name}.json'
    if os.path.exists(path):
        return name, 'exists'
    arm = dict(ARMS[task['arm']]); arm.update(task.get('override', {}))
    N, seed, B, drain = task['N'], task['seed'], task['B'], task['drain']
    rng = np.random.default_rng(seed)
    w = NetWorld(N, random_connected(N, 8, rng), np.zeros(N), seed=seed, **arm)
    # 40 quanta per place in total, but never fewer than 16 per store to start (amendment 2)
    tot = max(int(40 * N) - w.U(), 16 * N)
    w.q[:] = tot // N; w.q[:tot % N] += 1
    E0 = w.total_energy()
    t0 = time.time()
    snaps = []; tape = []
    block = 0
    while block < MAX_BLOCKS:
        w.run(B * N)
        block += 1
        if block % 10 == 0:
            snaps.append(snap(w, rng, block, 'cool'))
            if snaps[-1]['T'] < 0.15:
                break
        # proportional drain with stochastic rounding (ceil would strip every store of >= 1 quantum
        # per block, a sudden quench once stores hold ~1 quantum; see the pre-registration amendment)
        d = np.floor(w.q * drain + rng.random(N)).astype(np.int64)
        w.q -= d; tape.append(d)
    drained = int(sum(int(d.sum()) for d in tape))
    conserved = (w.total_energy() + drained == E0)
    final = snap(w, rng, block, 'final', full=True)
    connected = w.connected()
    if task.get('reheat'):
        for k, d in enumerate(reversed(tape)):
            w.q += d
            w.run(B * N)
            if (k + 1) % 10 == 0:
                snaps.append(snap(w, rng, block + k + 1, 'reheat'))
    rec = dict(task=task, arm=arm, E0=E0, conserved=conserved, connected=connected,
               blocks_cooling=block, seconds=time.time() - t0, snapshots=snaps, final=final)
    os.makedirs(OUT, exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(rec, fh)
    return name, round(time.time() - t0)


def tasks(which):
    T = []
    if which in ('main', 'all'):
        for arm in 'ABCD':
            for seed in (1, 2, 3):
                T.append(dict(name=f'main_{arm}_s{seed}', arm=arm, N=10000, seed=seed, B=1000, drain=0.10,
                              reheat=(seed == 1 and arm in 'CD')))
    if which in ('rate', 'all'):
        for arm in 'CD':
            for drain in (0.03, 0.01):
                T.append(dict(name=f'rate_{arm}_d{drain}', arm=arm, N=10000, seed=1, B=1000, drain=drain))
    if which in ('map', 'all'):
        for k0 in (4, 6, 8):
            for t0 in (1, 2, 3):
                T.append(dict(name=f'map_D_k{k0}_t{t0}', arm='D', N=4000, seed=1, B=1000, drain=0.10,
                              override=dict(k0=k0, t0=t0)))
    if which == 'slide':
        for arm in 'CD':
            for seed in (1, 2):
                T.append(dict(name=f'slide_{arm}_s{seed}', arm=arm, N=4000, seed=seed, B=1000, drain=0.10,
                              override=dict(p_slide=0.5)))
    return T


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    T = tasks(which)
    # shortest first (bank results early)
    T.sort(key=lambda t: (t['N'] / t['drain']))
    with Pool(procs) as p:
        for r in p.imap_unordered(run_world, T):
            print(r, flush=True)
