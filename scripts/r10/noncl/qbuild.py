import sys, json, time, itertools, math
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from quat import qm, BAS, tocoord
from xmodel import certify, bil
from nc_complete import edge_info
from lattice import edge_deltas
A=[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]
ROOTS=[v for v in itertools.product(range(-2,3),repeat=4) if bil(A,v,v)==2 and v>tuple(-x for x in v)]
def fvals(X):
    return [sum(v[i]*A[i][j]*sum(X[j][k]*v[k] for k in range(4)) for i in range(4) for j in range(4)) for v in ROOTS]
def pure_of_norm(n):
    r=math.isqrt(n); out=[]
    for a in range(-r,r+1):
        for b in range(-r,r+1):
            c2=n-a*a-b*b
            if c2<0: continue
            c=math.isqrt(c2)
            if c*c==c2:
                for cc in ({c,-c}):
                    v=(a,b,cc)
                    if math.gcd(math.gcd(a,b),cc)==1: out.append(v)
    return out
def canon_pure(n):
    return [v for v in pure_of_norm(n) if v[0]>=v[1]>=v[2]>=0]
def Xmat(c,A0,B0):
    a=(0,)+tuple(A0); b=(0,)+tuple(B0)
    cols=[]
    for j in range(4):
        q=qm(qm(a,BAS[j]),b); q=tuple(c*x for x in q)
        co=tocoord(q)
        if any(x.denominator!=1 for x in co): return None
        cols.append([int(x) for x in co])
    return [[cols[j][i] for j in range(4)] for i in range(4)]
def gen(D):
    t=1 if D%4==1 else 0
    for h in (1,2):
        c=F(1,h); N=D*h*h
        for n in range(1,N+1):
            if N%n: continue
            m=N//n
            for A0 in canon_pure(n):
                for B0 in pure_of_norm(m):
                    for sg in (1,-1):
                        X=Xmat(c*sg,A0,B0)
                        if X is None: continue
                        if t and any((X[i][j]+(i==j))%2 for i in range(4) for j in range(4)): continue
                        yield (h,n,m,A0,B0,sg),X
def run(D,Qt=2,ncert=3):
    dls=edge_deltas(D); Qs=edge_info(D)
    ks=[k for k in range(len(dls)) if Qs[k]==Qt]
    res=[]
    for key,X in gen(D):
        res.append((len(set(fvals(X))),key,X))
    res.sort(key=lambda r:-r[0])
    hist={}
    for r in res: hist[r[0]]=hist.get(r[0],0)+1
    cert=[]
    for nd,key,X in res:
        for k in ks:
            try: er,cl,G,b=certify(D,A,X,dls[k])
            except AssertionError: continue
            cert.append(dict(fdist=nd,key=str(key),edge=k,values=len(er[k][0]),rootpairs=er[k][1],X=X,classes=len(cl)))
            break
        if len(cert)>=ncert: break
    return dict(D=D,edges=ks,nX=len(res),hist=hist,cert=cert)
if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        t0=time.time(); r=run(D); r['sec']=round(time.time()-t0); print(json.dumps(r),flush=True)
