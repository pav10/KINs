import sys, itertools, numpy as np
from fractions import Fraction as F
a=int(sys.argv[1]); T=float(sys.argv[2])
r=np.sort(np.roots([1,-a,-(a+3),-1]).real)
V=np.array([[1,t,t*t] for t in r]); Vi=np.linalg.inv(V)
# vertices of simplex {x>=0, sum<=T} in embedding space -> box on p
verts=[np.zeros(3)]+[T*np.eye(3)[i] for i in range(3)]
P=np.array([Vi@v for v in verts]); lo=np.floor(P.min(0)).astype(int); hi=np.ceil(P.max(0)).astype(int)
els=[]
for p in itertools.product(*[range(lo[i],hi[i]+1) for i in range(3)]):
    e=V@np.array(p)
    if (e>1e-9).all() and e.sum()<=T+1e-9: els.append((tuple(p),e))
print("tp elements",len(els))
S=set(q for q,_ in els); E={q:e for q,e in els}
ind=[]
for q,e in els:
    dec=False
    for q2,e2 in els:
        if q2!=q and (e2<e-1e-9).all():
            q3=tuple(q[i]-q2[i] for i in range(3))
            if q3 in S: dec=True;break
    if not dec: ind.append(q)
print("indecomposables tr<=T",len(ind))
# exact arithmetic in Z[rho]
def mul(p,q):
    rr=[0]*5
    for i in range(3):
        for j in range(3): rr[i+j]+=p[i]*q[j]
    for k in (4,3):
        c=rr[k]; rr[k]=0; rr[k-1]+=a*c; rr[k-2]+=(a+3)*c; rr[k-3]+=c
    return tuple(rr[:3])
def pw(u,n):
    res=(1,0,0)
    for _ in range(n): res=mul(res,u)
    return res
e1=(0,0,1); e2=(1,2,1); e1i=pw((a+3+ a*0, 0,0),0)
ri=(-(a+3),-a,1); r1i=(2,a+1,-1); e1i=mul(ri,ri); e2i=mul(r1i,r1i)
def unit(i,j):
    u=(1,0,0)
    u=mul(u,pw(e1 if i>=0 else e1i,abs(i))); u=mul(u,pw(e2 if j>=0 else e2i,abs(j))); return u
def solve(M,b):
    import sympy; Ms=sympy.Matrix(M).T; return list(Ms.LUsolve(sympy.Matrix(b)))
U=[(1,0,0),e1,e2]; Dp=[mul(e1,e2i),e1,(1,0,0)]
h=(1,1,1)
Dpts=[]
ok=True; cls={}
for q in ind:
    found=None
    for i in range(-6,7):
        for j in range(-6,7):
            for name,tri in (("U",U),("D",Dp)):
                g=unit(i,j); verts=[mul(g,v) for v in tri]
                c=solve(verts,q)
                if all(x>=0 for x in c): found=(name,i,j,c,g);break
            if found:break
        if found:break
    if not found: print("NOT FOUND",q); ok=False; continue
    name,i,j,c,g=found
    # reduced element q/g
    gi=unit(-i,-j); red=mul(q,gi)
    if name=="U":
        good = red in [(1,0,0),e1,e2,h]
    else:
        good = (red[0]+red[2]==1)
    if not good: print("BAD",q,name,red,c); ok=False
    cls.setdefault(red,0); cls[red]+=1
print("all ok" if ok else "FAIL", "distinct reduced reps",len(cls))
