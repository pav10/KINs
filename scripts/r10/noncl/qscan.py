import sys, json, time
from qbuild import *
def run2(D,Qt=2):
    dls=edge_deltas(D); Qs=edge_info(D)
    ks=[k for k in range(len(dls)) if Qs[k]==Qt]
    res=sorted(((len(set(fvals(X))),key,X) for key,X in gen(D)), key=lambda r:-r[0])
    valid=0; best=None; hist={}
    for nd,key,X in res:
        if best is not None and nd<best['values']: break
        for k in ks:
            try: er,cl,G,b=certify(D,A,X,dls[k])
            except AssertionError: continue
            v=len(er[k][0])
            if best is None or v>best['values']:
                best=dict(values=v,key=str(key),edge=k,rootpairs=er[k][1],X=X,classes=len(cl),per_edge=[len(e[0]) for e in er])
    return dict(D=D,nX=len(res),fmax=res[0][0] if res else 0,best=best)
for D in map(int,sys.argv[1:]):
    t0=time.time(); r=run2(D); r['sec']=round(time.time()-t0,1); print(json.dumps(r),flush=True)
