import sys, json, time, itertools
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from xmodel import similarities, certify, bil
from nc_complete import edge_info
from lattice import edge_deltas
from quat import decompose
A=[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]
ROOTS=[]
for v in itertools.product(range(-2,3),repeat=4):
    if bil(A,v,v)==2 and v>tuple(-x for x in v): ROOTS.append(v)
assert len(ROOTS)==12
def fvals(X):
    return [sum(v[i]*A[i][j]*sum(X[j][k]*v[k] for k in range(4)) for i in range(4) for j in range(4)) for v in ROOTS]
def run(D, Qt=2, docert=True):
    t0=time.time()
    sols=similarities(A,D)
    hist={}
    best=None
    for X in sols:
        nd=len(set(fvals(X)))
        hist[nd]=hist.get(nd,0)+1
        if best is None or nd>best[0]: best=(nd,X)
    res=dict(D=D,nsol=len(sols),hist=hist,sec=round(time.time()-t0))
    if docert:
        dls=edge_deltas(D); Qs=edge_info(D)
        cert={}
        for X in sorted(sols,key=lambda X:-len(set(fvals(X)))):
            nd=len(set(fvals(X)))
            for k,dl in enumerate(dls):
                if Qs[k]!=Qt: continue
                try: er,cl,G,b=certify(D,A,X,dl)
                except AssertionError: continue
                cert.setdefault(nd,(k,len(er[k][0]),er[k][1],X))
            if len(cert)>=1 and max(cert)==nd and nd<=max(cert): pass
            if cert and nd< max(cert): break
        res['cert']={str(k):v for k,v in cert.items()}
    return res
if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        print(json.dumps(run(D)),flush=True)
