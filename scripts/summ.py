import json,sys
for f in sys.argv[1:]:
    print(f)
    rows=[json.loads(l) for l in open(f)]
    for d in rows:
        if d['epoch']%2500==0 or d['rep_frac']>0:
            print(' ',d['epoch'],round(d['rep_frac'],3),'hoe',round(d['hoe'],2),'dom',round(d['dominance'],4),d['n_distinct'],'steps',d['steps'],'x',d['rep_mean_x'],'ones',round(d['ones_frac_tapes'],3),'wfail',d['writes_failed'],d['wall'])
