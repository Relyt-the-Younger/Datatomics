"""Metropolis yardstick for R3b: same lattice, same matter moves, same bond energies as revworld,
sampled at a fixed temperature T with acceptance min(1, exp(delta_e / T)). No field, no gate.
Moves that change bond energy by more than 12 quanta are refused, as in revworld."""
import numpy as np
from numba import njit

from datatomics.revworld import block_bond, turn_J, turn_K


@njit(cache=True)
def seed_mc(s):
    np.random.seed(s)


@njit(cache=True)
def mc_steps(M, O, L, T, n_steps, stats):
    for _ in range(n_steps):
        x0 = np.random.randint(L); y0 = np.random.randint(L)
        x1 = (x0 + 1) % L; y1 = (y0 + 1) % L
        a = y0 * L + x0; b = y0 * L + x1; c = y1 * L + x1; d = y1 * L + x0
        if (O[a] | O[b] | O[c] | O[d]) == 0:
            continue
        move = np.random.randint(3)
        oa = O[a]; ob = O[b]; oc = O[c]; od = O[d]
        ma = M[a]; mb = M[b]; mc = M[c]; md = M[d]
        e0 = block_bond(O, M, L, x0, y0)
        if move == 0:
            O[a] = ob; O[b] = oa; O[d] = oc; O[c] = od
            M[a] = mb; M[b] = ma; M[d] = mc; M[c] = md
        elif move == 1:
            O[a] = od; O[d] = oa; O[b] = oc; O[c] = ob
            M[a] = md; M[d] = ma; M[b] = mc; M[c] = mb
        else:
            useJ = np.random.random() < 0.5
            for s in (a, b, c, d):
                if O[s]:
                    M[s] = turn_J(M[s]) if useJ else turn_K(M[s])
        de = block_bond(O, M, L, x0, y0) - e0
        ok = (de <= 12 and de >= -12) and (de >= 0 or np.random.random() < np.exp(de / T))
        if ok:
            stats[0] += 1
        else:
            O[a] = oa; O[b] = ob; O[c] = oc; O[d] = od
            M[a] = ma; M[b] = mb; M[c] = mc; M[d] = md
            stats[1] += 1
