import sys, json, time; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from xmodel import *
from nc_complete import edge_info
LAT = {'D4': [[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]],
       'A2A2': [[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]],
       'A3+4': [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,0],[0,0,0,4]],
       'A3+8': [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,0],[0,0,0,8]],
       'A2A1+6': [[2,-1,0,0],[-1,2,0,0],[0,0,2,0],[0,0,0,6]],
       'A4': [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]]}
name, Qt = sys.argv[1], int(sys.argv[2])
A = LAT[name]
for D in map(int, sys.argv[3:]):
    t0 = time.time()
    dls = edge_deltas(D); Qs = edge_info(D)
    sols = similarities(A, D)
    best = {}
    for k, dlt in enumerate(dls):
        if Qs[k] != Qt: continue
        for Xm in sols:
            try:
                er, cl, G, basis = certify(D, A, Xm, dlt)
            except AssertionError:
                continue
            key = (len(er[k][0]), len(cl))
            if key > best.get(k, ((0, 0),))[0]:
                best[k] = (key, [len(v) for v, _ in er], [r for _, r in er], Xm, [str(v) for v in er[k][0]])
    out = {str(k): dict(Q=Qs[k], values=v[0][0], classes=v[0][1], per_edge=v[1], rootpairs=v[2], X=v[3]) for k, v in best.items()}
    print(json.dumps(dict(lat=name, D=D, nsol=len(sols), best=out, sec=round(time.time()-t0))), flush=True)
