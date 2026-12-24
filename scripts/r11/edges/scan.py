import sys,json,time
sys.path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from edgemodel import run
out=sys.argv[1]
for D in map(int,sys.argv[2:]):
    t=time.time(); r,st=run(D); r['sec']=round(time.time()-t,1)
    best={}
    for k,c in st.items():
        key=(k[0]==1, k[3])
        if key not in best: best[key]=dict(n=k[0],k=k[1],v=k[2],ssq=k[3])
    r['top']=[best[k] for k in sorted(best) if k[1]>=max(2,r['S2']-1)]
    open(out,'a').write(json.dumps(r)+'\n')
    print(D,r['s'],r['u'],r['Q'],r['S2'],r['nlat'],r['sec'],flush=True)
