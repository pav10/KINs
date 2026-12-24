"""D4 model for the unit edge (s=1, Delta=m^2+4): Lambda = Hurwitz order H, b(x,y)=2Re(x ybar),
Y = g L_a R_b, conditions: Y(H) in H, X=(Y+m)/2 integral on H, b_X(x,x)=g Re(a x b xbar)+m|x|^2 even.
values j_x = b_X(x,x)/2 for the 12 units x mod +-1."""
import sys, json, time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from math import isqrt, gcd
from quat import qmul, reps3
from fast import class_ids, valid
h=F(1,2)
HB=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(h,h,h,h)]
def conj(q): return (q[0],-q[1],-q[2],-q[3])
def inH(q):
    d=[F(x).denominator for x in q]
    return all(x==1 for x in d) or (all(x==2 for x in d))
UN=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]+[(h,s1*h,s2*h,s3*h) for s1 in(1,-1) for s2 in (1,-1) for s3 in (1,-1)]
def admissible(g,a,b,m):
    A=(0,)+tuple(a); B=(0,)+tuple(b)
    for x in HB:
        y=tuple(g*c for c in qmul(qmul(A,x),B))
        if not inH(y): return False
        z=tuple((y[i]+m*x[i])/2 for i in range(4))
        if not inH(z): return False
        q=qmul(y,conj(x))[0]+m*sum(c*c for c in x)
        if F(q).denominator!=1 or q%2: return False
    return True
def jvals(g,a,b,m):
    A=(0,)+tuple(a); B=(0,)+tuple(b); out=[]
    for x in UN:
        q=g*qmul(qmul(qmul(A,x),B),conj(x))[0]+m
        assert F(q).denominator==1 and q%2==0
        out.append(int(q)//2)
    return out
def canon(a): return tuple(sorted(map(abs,a)))
def run(m, allrec=False):
    Dl=m*m+4
    ids=class_ids(m)
    cfgs=[(F(1),Dl),(F(1,2),4*Dl)] if m%2 else [(F(2),Dl//4)]
    best=(0,0,None); nadm=0; hist={}
    for g,N in cfgs:
        for d1 in range(1,N+1):
            if N%d1: continue
            RA=reps3(d1); RB=reps3(N//d1)
            if not RA or not RB: continue
            for a in RA:
                if not (a[0]>=a[1]>=a[2]>=0): continue   # mod Aut: signed perms act on (a,b) jointly up to ...
                for b in RB:
                    if not admissible(g,a,b,m): continue
                    nadm+=1
                    J=jvals(g,a,b,m)
                    assert all(0<=j<=m for j in J)
                    nv=len(set(J)); nc=len({ids[j] for j in J})
                    hist[(nv,nc)]=hist.get((nv,nc),0)+1
                    if (nc,nv)>best[:2]: best=(nc,nv,dict(g=str(g),a=a,b=b,J=sorted(J)))
    return dict(m=m,D=(Dl if m%2 else Dl//4),kappa=len(set(ids)),nadm=nadm,classes=best[0],values=best[1],w=best[2],hist={str(k):v for k,v in sorted(hist.items())})
if __name__=='__main__':
    for m in range(int(sys.argv[1]),int(sys.argv[2])+1):
        if not valid(m): continue
        t0=time.time(); r=run(m); r['sec']=round(time.time()-t0,1); print(json.dumps(r),flush=True)
