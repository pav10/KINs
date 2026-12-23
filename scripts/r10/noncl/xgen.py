import sys, json, time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from xmodel import similarities, certify
from nc_complete import edge_info
from lattice import edge_deltas
def gram(name,j):
    if name=='A3': return [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,0],[0,0,0,4*j]]
    if name=='A2A1': return [[2,-1,0,0],[-1,2,0,0],[0,0,2,0],[0,0,0,2*j]]
def run(name,j,D,Qt):
    A=gram(name,j); t0=time.time()
    dls=edge_deltas(D); Qs=edge_info(D); ks=[k for k in range(len(dls)) if Qs[k]==Qt]
    sols=similarities(A,D); t1=time.time()
    best={}
    for X in sols:
        for k in ks:
            try: er,cl,G,b=certify(D,A,X,dls[k])
            except AssertionError: continue
            v=len(er[k][0])
            if v>best.get(k,(0,))[0]: best[k]=(v,er[k][1],X,[str(x) for x in er[k][0]])
    return dict(lat=name,j=j,D=D,nsol=len(sols),tsim=round(t1-t0,1),t=round(time.time()-t0,1),best={str(k):v for k,v in best.items()})
if __name__=='__main__':
    name,Qt=sys.argv[1],int(sys.argv[2]); js=list(map(int,sys.argv[3].split(',')))
    for D in map(int,sys.argv[4:]):
        for j in js: print(json.dumps(run(name,j,D,Qt)),flush=True)
