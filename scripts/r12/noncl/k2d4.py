import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""k = 2 (D = u^2+2 squarefree, s = 2, mu = u + sqrt D): all valid D4 structures (Thm 19.11),
values 1 + j mu, j = (u - sg*A.gB)/2 on E1 and their conjugates on E2; exact class count mod (K^x)^2."""
import sys, math, json
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r11/noncl_q2',R+'scripts/r10/noncl',R+'src']
from rqf import QF, same_square_class
from fam import TT, act, dot
def sqfree(n):
    i=2
    while i*i<=n:
        if n%(i*i)==0: return False
        i+=1
    return True
def reps(n):
    r=math.isqrt(n); out=[]
    for a in range(-r,r+1):
        for b in range(-r,r+1):
            c2=n-a*a-b*b
            if c2<0: continue
            c=math.isqrt(c2)
            if c*c==c2 and math.gcd(a,b,c)==1:
                out.append((a,b,c))
                if c: out.append((a,b,-c))
    return out
def nclasses(vals):
    rp=[]
    for v in vals:
        if not any(same_square_class(v,r) for r in rp): rp.append(v)
    return len(rp)
def k2(u):
    D=u*u+2; mu=QF(D,u,1); best=(0,0,None); cache={}
    for n1 in range(1,math.isqrt(D)+1):
        if D%n1: continue
        n2=D//n1
        if D%4==2:
            odd=n1 if n1%2 else n2
            if odd%8!=3: continue
        As=[v for v in reps(n1) if v[0]>=v[1]>=v[2]>=0]; Bs=reps(n2)
        for A in As:
            gA=[act(g,A) for g in TT]
            for B in Bs:
                if D%4==2:
                    o=A if n1%2 else B
                    if not all(x%2 for x in o): continue
                for sg in (1,-1):
                    J=frozenset((u-sg*dot(x,B)) for x in gA)
                    if any(j%2 for j in J): continue
                    J=frozenset(j//2 for j in J)
                    assert all(0<=j<=u for j in J)
                    if J in cache: continue
                    v1=[QF(D,1)+mu*j for j in J]; nc=nclasses(v1+[v.conj() for v in v1]); cache[J]=nc
                    if (nc,len(J))>best[:2]: best=(nc,len(J),(A,B,sg,sorted(J)))
    return dict(D=D,u=u,S_D4=best[0],values=best[1],w=best[2])
if __name__=='__main__':
    for u in range(int(sys.argv[1]),int(sys.argv[2])+1):
        if sqfree(u*u+2): print(json.dumps(k2(u)),flush=True)
