"""RC1 runner (results/RC1_PREREGISTRATION.md): rule-creep robustness sweep and ablations.
python -m datatomics.run_rc1"""
import json
import os
from collections import Counter
from multiprocessing import Pool

from datatomics.run_t3 import run

SEEDS = range(2)        # budget cut (addendum 2026-12-18)

OUT = 'results/rc1'
BIG4 = {'(0, 1, 1, 2, 2, 3)', '(1, 1, 1, 2, 2, 2)', '(1, 1, 1, 1, 2, 3)', '(0, 1, 2, 2, 2, 2)'}
DENS = 0.05
F0 = 0.1
# name: (rule, prm=[w_core, lam_overlap, need_neutral, rim_switch])
GEN = {
    'w1': (1, 1, 1, 1), 'w2': (2, 1, 1, 1), 'w5': (5, 1, 1, 1),
    'any_full_core': (3, 1, 0, 1), 'no_overlap_cost': (3, 0, 1, 1), 'no_rim_switch': (3, 1, 1, 0),
}
PAIR_FIELDS = (0.02, 0.1, 0.3)


def summarise(R):
    mass = Counter(); rings = Counter(); surv = []
    for r in R:
        mass.update(r['mass'])
        for c, o in r['comps']:
            rings[str(tuple(c))] += o
        if r['survival'] is not None:
            surv.append(r['survival'])
    tm = sum(mass.values()); nr = sum(rings.values())
    top4 = [c for c, _ in rings.most_common(4)]
    return dict(ring_mass=mass.get('ring', 0) / tm if tm else 0, sheet_mass=mass.get('sheet', 0) / tm if tm else 0,
                open_mass=mass.get('open', 0) / tm if tm else 0, n_rings=nr,
                survival=sum(surv) / len(surv) if surv else None, top4=top4,
                big4_overlap=len(BIG4 & set(top4)), big4_share=sum(rings[c] for c in BIG4) / nr if nr else None,
                neutral=[r['neutral_obs'] for r in R], T=[r['T_end'] for r in R])


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    jobs = [(DENS, F0, s, 'gen', list(p)) for p in GEN.values() for s in SEEDS]
    jobs += [(DENS, f, s, 'pair') for f in PAIR_FIELDS for s in SEEDS]
    with Pool(4) as pool:
        res = pool.map(run, jobs, chunksize=1)
    summ = {}
    for name, p in GEN.items():
        summ[name] = summarise([r for r in res if r['rule'] == 'gen' and tuple(r['prm']) == p])
    for f in PAIR_FIELDS:
        summ[f'pair_f{f}'] = summarise([r for r in res if r['rule'] == 'pair' and r['field0'] == f])
    # comparison arms from earlier records, same condition
    t4 = json.load(open('results/t4/T4.json'))['runs']
    t3 = json.load(open('results/t3/T3.json'))['runs']
    t3c = json.load(open('results/t3/T3c.json'))['runs']
    pick = lambda R, rule: [r for r in R if r['density'] == DENS and r['field0'] == F0 and r.get('rule', 'edge') == rule
                            and r['seed'] in SEEDS]
    summ['satcore_w3'] = summarise(pick(t4, 'satcore'))
    summ['abl_no_core(sat)'] = summarise(pick(t4, 'sat'))
    summ['abl_no_saturation(core3)'] = summarise(pick(t3c, 'core3'))
    summ['abl_none(edge)'] = summarise(pick(t3, 'edge'))
    ok = {n: bool(summ[n]['ring_mass'] >= 0.10 and summ[n]['big4_overlap'] >= 3) for n in GEN}
    plateau = sum(ok.values()) >= 5
    pair_ok = any(summ[f'pair_f{f}']['ring_mass'] >= 0.10 and summ[f'pair_f{f}']['big4_overlap'] >= 3 for f in PAIR_FIELDS)
    out = dict(arm_holds=ok, plateau=bool(plateau), pair_replacement_viable=bool(pair_ok), summary=summ, runs=res)
    with open(f'{OUT}/RC1.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(json.dumps({k: v for k, v in out.items() if k != 'runs'}, indent=1, default=str))
