"""Thm F certificate with CLOSED window [1, eps] (needed for the tau-reduction E2 -> E0, which swaps the vertices
1 and eps).  Reports, per (u1,u2,u3), max closed count mc, max half-open count mh, #shapes with closed count >= 7,
and the non-split ones among them."""
import sys
from fractions import Fraction as F
from wcount import cfv, shapes, norm1, qf
def split(Y): return any(all(Y[i][j]==0 for j in range(3) if j!=i) for i in range(3))
def ptsA(u1,u2,u3,Y):
    w=2+u2*u3; n=1+u1*u2
    P1=[[ (n if i==j else 0)-u2*Y[i][j] for j in range(3)] for i in range(3)]
    P2=[[ w*P1[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)]
    pts=set(Y[i][i] for i in range(3))
    for y in norm1(P1):
        nn=sum(t*t for t in y); assert (nn-1)%u2==0; pts.add(u1+(nn-1)//u2)
    for y in norm1(P2):
        nn=sum(t*t for t in y); j=F(nn-1-u2*u3, u2*w); assert j.denominator==1; pts.add(u1+u3+int(j))
    return pts
def ptsB(u1,u2,u3,Y):
    P0=[[ (1 if i==j else 0)+u2*Y[i][j] for j in range(3)] for i in range(3)]
    P2=[[ ((1+u2*u3) if i==j else 0)-u2*Y[i][j] for j in range(3)] for i in range(3)]
    pts=set(u1+Y[i][i] for i in range(3))
    for y in norm1(P0): pts.add(u1+qf(Y,y))   # E0 point at distance k = -y^T Y1 y back from beta1
    for y in norm1(P2):
        nn=sum(t*t for t in y); j=F(nn-1,u2); assert j.denominator==1; pts.add(u1+u3+int(j))
    return pts
def scan(u1,u2,u3):
    tol=1e-9; mc=mh=0; big=[]; end=2*u1+u3
    hiA=u1+1/float(cfv([u2,u3,u2,u1])); e=1/float(cfv([u2,u1]))
    for case,gen,fn in (('A',shapes(0,u1,u1+1,-tol,hiA+tol),ptsA),('B',shapes(0,u3,u3+1,-e-tol,u3+e+tol),ptsB)):
        for Y in gen:
            p=fn(u1,u2,u3,Y); c=len(p); h=len(p-{end})
            mc=max(mc,c); mh=max(mh,h)
            if c>=7: big.append((case,Y,c,sorted(p)))
    ns=[b for b in big if not split(b[1])]
    return mc,mh,len(big),ns
if __name__=="__main__":
    U1lo,U1,U2,U3=map(int,sys.argv[1:5])
    for u1 in range(U1lo,U1+1):
        for u2 in range(1,U2+1):
            for u3 in range(1,U3+1):
                mc,mh,nb,ns=scan(u1,u2,u3)
                print(u1,u2,u3,"closed",mc,"half",mh,"n7",nb,"nonsplit",ns[:3],flush=True)
