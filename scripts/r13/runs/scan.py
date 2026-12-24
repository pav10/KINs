import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,time,signal
from multiprocessing import Pool
from edgemodel import run
TMAX=int(sys.argv[3]) if len(sys.argv)>3 else 120
class TO(Exception): pass
def h(*a): raise TO()
def work(line):
    p=line.split(); D=int(p[0]); s=int(p[1]); cf=list(map(int,p[2:]))
    signal.signal(signal.SIGALRM,h); signal.alarm(TMAX)
    t=time.time()
    try:
        r,st=run(D); signal.alarm(0)
    except TO:
        return dict(D=D,s=s,cf=cf,timeout=True)
    best={}
    for k,c in st.items():
        if k[3]>=r['S2']-1: best.setdefault(k[3],[]).append(dict(n=k[0],k=k[1],v=k[2],cnt=c))
    r['cf']=cf; r['sec']=round(time.time()-t,1); r['top']=best
    return r
if __name__=='__main__':
    lines=[l for l in open(sys.argv[1]) if l.strip()]
    out=sys.argv[2]
    done=set()
    try:
        for l in open(out): done.add(json.loads(l)['D'])
    except FileNotFoundError: pass
    lines=[l for l in lines if int(l.split()[0]) not in done]
    with Pool(1) as p:
        for r in p.imap_unordered(work,lines,chunksize=1):
            open(out,'a').write(json.dumps(r)+'\n')
            print(r['D'],r['s'],r.get('u'),r.get('S2'),r.get('sec'),'TIMEOUT' if r.get('timeout') else r['wit']['k'],flush=True)
