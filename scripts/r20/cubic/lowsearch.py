# Lower-bound search on simplest cubic K_a (O = Z[rho]): classical binary M = (O^2, G), G = [[al, be],[be, ga]].
# Indecomposable values over A' are exactly Q(v) with b(v,v) = T1(Q(v)) = 1 (b = T1∘B integral, pos. def.).
# Counts square classes of these values (PARI nfissquare), and flags representation of h-class via h*x^2 test skipped.
import sys, itertools, math
import numpy as np, cypari2
pari = cypari2.Pari()
a = int(sys.argv[1]); BOX = int(sys.argv[2]) if len(sys.argv) > 2 else 1
def mul(p,q):
    r=[0]*5
    for i in range(3):
        for j in range(3): r[i+j]+=p[i]*q[j]
    for k in (4,3):
        c=r[k]; r[k]=0; r[k-1]+=a*c; r[k-2]+=(a+3)*c; r[k-3]+=c
    return r[:3]
def add(*ps): return [sum(t) for t in zip(*ps)]
def sc(c,p): return [c*t for t in p]
roots = np.roots([1,-a,-(a+3),-1]).real
def tp(p): return all(p[0]+p[1]*t+p[2]*t*t > 1e-9 for t in roots)
T1 = lambda p: p[0]+p[2]
basis=[[1,0,0],[0,1,0],[0,0,1]]
pari(f'NF=nfinit(y^3-{a}*y^2-({a}+3)*y-1)')
def issq(p): return len(pari(f'nfroots(NF, x^2-({p[0]}+{p[1]}*y+{p[2]}*y^2))'))>0
# A' points
Ap=[]
for p2 in range(0,a+3):
    for p1 in range(-(a*a+3*a+3),1):
        p=[1-p2,p1,p2]
        if tp(p): Ap.append(p)
print("A' points:", len(Ap), "expected", (a+1)*(a+2)//2+3)
def gram6(al,be,ga):
    vecs=[(e,[0,0,0]) for e in basis]+[([0,0,0],e) for e in basis]
    def B(v,w):
        x,y=v; X,Y=w
        return T1(add(mul(al,mul(x,X)), mul(be,add(mul(x,Y),mul(X,y))), mul(ga,mul(y,Y))))
    return [[B(v,w) for w in vecs] for v in vecs], vecs
def norm1(G):
    M=pari.matrix(6,6,[c for row in G for c in row])
    res=pari.qfminim(M,1,flag=2)   # vectors of norm <= 1 (flag=2: exact)
    return [[int(res[2][i,j]) for i in range(6)] for j in range(len(res[2]))]
def Q(al,be,ga,c):
    x=c[:3]; y=c[3:]
    return add(mul(al,mul(x,x)), sc(2,mul(be,mul(x,y))), mul(ga,mul(y,y)))
best=(0,None)
sm=[p for p in itertools.product(range(-BOX,BOX+1),repeat=3)]
cands=Ap
for al in cands:
  for ga in cands:
    for be in sm:
        be=list(be)
        det=add(mul(al,ga),sc(-1,mul(be,be)))
        if not tp(det): continue
        G,_=gram6(al,be,ga)
        pass
        vs=norm1(G)
        vals=[Q(al,be,ga,c) for c in vs]
        reps=[]
        for v in vals:
            if not any(issq(mul(v,w)) for w in reps): reps.append(v)
        if len(reps)>best[0]:
            best=(len(reps),(al,be,ga,reps)); print(len(reps),best[1],flush=True)
print("best",best[0])
