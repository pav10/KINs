import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Independent exact check of the Run Theorem (no edge model, no short-vector enumeration).
K=Q(sqrt D), y=(t+sqrt D)/2=[t;P,y], beta_{-1}=1, beta_0=y, beta_i=P_i beta_{i-1}+beta_{i-2};
alpha_j=beta_{2j-1}, mu_j=beta_{2j}.  G=[[alpha_1,c mu_1],[c mu_1,alpha_2]], v_j = W^{j-1} e_1, W=[[0,1],[1,bc]].
Checks: Q(v_j)=alpha_j (1<=j<=r+1), Q(v_0)=alpha_1-a mu_0, Q(v_{r+2})=alpha_{r+1}+a mu_{r+1}, B(v_j,v_{j+1})=c mu_j,
det G totally positive, every value has a totally positive delta in O^vee with Tr(delta value)=1 (indecomposable),
and the r+3 values are pairwise distinct mod K^x2."""
import sys
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from fractions import Fraction as F
from rqf import QF, same_square_class
from construct import fields_for, runP
def check(U,a,b,r,D,t):
    c=int(round((a//b)**.5)); assert b*c*c==a and t%2==1 and D%4==1
    P=runP(U,a,b,r); y=QF(D,F(t,2),F(1,2)); one=QF(D,1,0)
    be=[one,y]                                   # beta_{-1}, beta_0
    for x in P: be.append(QF(D,x,0)*be[-1]+be[-2])
    B=lambda i: be[i+1]
    al=lambda j: B(2*j-1); mu=lambda j: B(2*j)
    assert abs(B(len(P)).norm())==1               # last vertex is a unit
    cm=QF(D,c,0)*mu(1); G=[[al(1),cm],[cm,al(2)]]
    det=G[0][0]*G[1][1]-cm*cm; assert det.is_tot_pos() and G[0][0].is_tot_pos()
    def Bf(v,w): return sum((QF(D,v[i]*w[j],0)*G[i][j] for i in range(2) for j in range(2)),QF(D,0,0))
    n=b*c
    v={1:(1,0),2:(0,1)}
    for j in range(3,r+3): v[j]=tuple(v[j-2][i]+n*v[j-1][i] for i in range(2))      # rho v_{j-1} = v_{j-2}+n v_{j-1}
    v[0]=tuple(v[2][i]-n*v[1][i] for i in range(2))
    vals=[]
    for j in range(0,r+3):
        q=Bf(v[j],v[j]); vals.append(q)
        if 1<=j<=r+1: assert q==al(j)
        if j<r+2: assert Bf(v[j],v[j+1])==QF(D,c,0)*mu(j)
    assert vals[0]==al(1)-QF(D,a,0)*mu(0) and vals[0]==al(0)+QF(D,U-a,0)*mu(0)
    assert vals[r+2]==al(r+1)+QF(D,a,0)*mu(r+1)
    sq=QF(D,0,1)
    for j,q in enumerate(vals):                   # delta = -+mu'/sqrtD on the edge through the value
        m=mu(min(max(j,0),r+1)) if j>0 else mu(0)
        dl=m.conj()/sq
        if not dl.is_tot_pos(): dl=QF(D,-1,0)*dl
        assert dl.is_tot_pos() and (dl*q).trace()==1 and (dl*m).trace()==0, j
    for i in range(len(vals)):
        for j in range(i): assert not same_square_class(vals[i],vals[j]),(i,j)
    return len(vals), int(det.norm())
if __name__=='__main__':
    for r in list(range(1,15))+[18,24,36,42]:
        for D,t in fields_for(runP(2,1,1,r),need=3):
            if t%2==0: continue
            print('r',r,'s',2*r+4,'D',D,'distinct classes, N(det):',check(2,1,1,r,D,t),flush=True)
