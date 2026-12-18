"""Score N2 against results/N2_PREREGISTRATION.md. Prints a summary and writes results/n2/summary.json."""
import glob
import json


def has_dim(s):
    if s['d_ball'] is None or s['d_spec'] is None:
        return None
    if s['d_ball_window'] < 3 or s['d_spec_window'] < 3:
        return None
    if abs(s['d_ball'] - s['d_spec']) > 0.3:
        return None
    return (s['d_ball'] + s['d_spec']) / 2


def load():
    R = {}
    for f in sorted(glob.glob('results/n2/*.json')):
        if f.endswith('summary.json'):
            continue
        r = json.load(open(f))
        R[r['task']['name']] = r
    return R


def main():
    R = load()
    out = dict(worlds={}, arms={})
    for n, r in R.items():
        f = r['final']
        cool = [s for s in r['snapshots'] if s['leg'] == 'cool']
        out['worlds'][n] = dict(final_dim=has_dim(f), last3=[has_dim(s) for s in cool[-3:]],
                                T=f['T'], U_per=f['U_per'], mean_deg=f['mean_deg'], mean_tri=f['mean_tri'],
                                tets=f['tets'], manifold=f['manifold'], d_ball=f['d_ball'],
                                d_spec=f['d_spec'], diameter=f['diameter'], blocks=r['blocks_cooling'],
                                conserved=r['conserved'], connected=r['connected'],
                                any_snapshot_dim=any(has_dim(s) is not None for s in r['snapshots']))
    for arm in 'ABCD':
        ws = [out['worlds'].get(f'main_{arm}_s{s}') for s in (1, 2, 3)]
        if None in ws:
            out['arms'][arm] = 'incomplete'
            continue
        dims = [w['final_dim'] for w in ws]
        p1 = None not in dims and max(dims) - min(dims) <= 0.3
        p2 = p1 and all(all(x is not None and abs(x - w['final_dim']) <= 0.3 for x in w['last3']) for w in ws)
        out['arms'][arm] = dict(P1=bool(p1), P2=bool(p2), dims=dims)
    others = {n: w['final_dim'] for n, w in out['worlds'].items() if not n.startswith('main')}
    arms_done = all(isinstance(out['arms'].get(a), dict) for a in 'ABCD')
    if arms_done:
        p3 = not out['arms']['A']['P1']
        passed = [a for a in 'BCD' if out['arms'][a]['P1'] and out['arms'][a]['P2']]
        if passed and p3:
            verdict = 'PASS pending doubling run (' + ','.join(passed) + ')'
        elif any(v is not None for v in others.values()):
            verdict = 'PARTIAL'
        else:
            verdict = 'KILL'
        out['verdict'] = verdict
        out['P3_control_fails'] = p3
    with open('results/n2/summary.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    for n, w in out['worlds'].items():
        print(n.ljust(18), 'dim', w['final_dim'], 'ball', w['d_ball'] and round(w['d_ball'], 2),
              'spec', w['d_spec'] and round(w['d_spec'], 2), 'diam', w['diameter'], 'deg', round(w['mean_deg'], 2),
              'tri', round(w['mean_tri'], 2), 'tets', w['tets'], 'surf', round(w['manifold'], 2),
              'U', round(w['U_per'], 2), 'ok' if w['conserved'] and w['connected'] else 'BAD')
    print(json.dumps(out['arms']), out.get('verdict'))


if __name__ == '__main__':
    main()
