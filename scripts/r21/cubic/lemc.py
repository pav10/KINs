import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# Lemma C check: R >= log^2(d/64)/48 (elementary) and Cusick R >= log^2(d/4)/16 on 832 fields + simplest
import json, math, sys
for fn in [(_R + '/scripts/r19/cbound/kappa_all.jsonl'),(_R + '/scripts/r19/cbound/kappa_simplest.jsonl')]:
    worst=None; worstc=None; n=0
    for line in open(fn):
        r=json.loads(line); d=r["disc"]; R=r["R"]
        if d<=64: continue
        n+=1
        q=R/(math.log(d/64)**2/48); qc=R/(math.log(d/4)**2/16)
        if worst is None or q<worst[0]: worst=(q,d,R)
        if worstc is None or qc<worstc[0]: worstc=(qc,d,R)
    print(fn.split('/')[-1], n, "min R/LemmaC =%.3f at d=%d R=%.4f"%worst, " min R/Cusick =%.3f at d=%d R=%.4f"%worstc)
