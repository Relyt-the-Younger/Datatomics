import glob, json, os
for f in sorted(glob.glob("runs/m2b/*.jsonl")):
    r = [json.loads(l) for l in open(f)]
    ign = next((d["epoch"] for d in r if d["rep"] >= 0.10 and d["hoe"] > 2), None)
    print(os.path.basename(f)[:-6], r[-1]["epoch"], "ign", ign, "maxrep", round(max(d["rep"] for d in r), 2),
          "maxpar", round(max(d["par"] for d in r), 2), "now", round(r[-1]["rep"], 2), round(r[-1]["par"], 2))
