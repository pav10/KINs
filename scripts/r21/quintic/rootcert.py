# Rigorous (exact-rational interval arithmetic) proof of the root pattern + layer constants for the family
#   f = (x^2-x-1)(v^2 x q(x) - 1) + x,  q(x) = x^2-(phi^2+s)x+phi(phi-s),  phi=u/v, s=t/v, eps=1/v^2,
# for ALL v >= V0 (m odd) and all s in [S0,S1].
import sys, math
from fractions import Fraction as Fr
class I:
    def __init__(s,a,b=None):
        b=a if b is None else b; s.a=Fr(a); s.b=Fr(b); assert s.a<=s.b
    def __add__(s,o): o=o if isinstance(o,I) else I(o); return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): o=o if isinstance(o,I) else I(o); return s+(-o)
    def __rsub__(s,o): return I(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o); p=[s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b]; return I(min(p),max(p))
    __rmul__=__mul__
    def inv(s): assert s.a>0 or s.b<0; return I(1/s.b,1/s.a)
    def __truediv__(s,o): o=o if isinstance(o,I) else I(o); return s*o.inv()
    def __rtruediv__(s,o): return I(o)*s.inv()
    def pos(s): return s.a>0
    def neg(s): return s.b<0
V0=int(sys.argv[1]); S0=Fr(sys.argv[2]); S1=Fr(sys.argv[3]); N=int(sys.argv[4]); THETA=Fr(2,5)
LAM=I(Fr(16180339887,10**10),Fr(16180339888,10**10)); R5=I(Fr(22360679774,10**10),Fr(22360679775,10**10))
E=I(0,Fr(1,V0*V0)); IL=I(Fr(6180339887,10**10),Fr(6180339888,10**10))   # 1/lam
PHI=IL-E                                                                    # phi in [1/lam - eps, 1/lam]
def q(x,s): return x*x-(PHI*PHI+s)*x+PHI*(PHI-s)
def fov2(x,s,e): return (x*x-x-1)*(x*q(x,s)-e)+e*x        # f/v^2 at fixed x
worst={'L4':0,'L3':0,'spr':10}
ok=True
for j in range(N):
    sa=S0+(S1-S0)*j/N; sb=S0+(S1-S0)*(j+1)/N; s=I(sa,sb)
    # float guesses for r3,r4 (only used to choose rational test points)
    def rr(sf):
        p=1/((1+5**.5)/2); B=p*p+sf; C=p*(p-sf); d=(B*B-4*C)**.5; return (B-d)/2,(B+d)/2
    r3a,r4a=rr(float(sa)); r3b,r4b=rr(float(sb))
    lo3,hi3=min(r3a,r3b),max(r3a,r3b); lo4,hi4=min(r4a,r4b),max(r4a,r4b)
    d=0.004
    a1=Fr(lo3-d).limit_denominator(10**6); a2m=Fr(hi3+d).limit_denominator(10**6)
    a2p=Fr(lo4-d).limit_denominator(10**6); a3=Fr(hi4+d).limit_denominator(10**6)
    c0=PHI*(PHI-s); assert c0.pos()
    h=3*E/c0
    Bh=2-3*(PHI*PHI+s)*h/c0+3*h*h/c0
    fh=(h*h-h-1)*Bh+h
    conds=[fh.neg(), fov2(I(a1),s,E).neg(), fov2(I(a2m),s,E).pos(), fov2(I(a2p),s,E).pos(), fov2(I(a3),s,E).neg()]
    x5=LAM-THETA*E
    f5=-THETA*(R5-THETA*E)*(x5*q(x5,s)-E)+x5
    conds.append(f5.neg())
    hmax=h.b; conds.append(Fr(hmax)<a1)
    if not all(conds): print('FAIL at',sa,sb,conds); ok=False; continue
    # root boxes
    LAMP=I(-IL.b,-IL.a)   # lam' = -1/lam
    box=[I(LAMP.a, LAMP.b+Fr(1,V0*V0)), I(0,hmax), I(a1,a2m), I(a2p,a3), I(LAM.a-THETA*Fr(1,V0*V0),LAM.b)]
    def dist(A,B):
        return max(B.a-A.b, A.a-B.b)
    def L(idx):
        tot=Fr(0)
        for i in idx:
            pr=Fr(1)
            for k in idx:
                if k!=i: dd=dist(box[i],box[k]); assert dd>0; pr*=dd
            tot+=1/pr
        return tot
    L4=L(range(5)); L3=L([0,2,3,4])
    spr=max(dist(box[0],box[c])*dist(box[c],box[4]) for c in (2,3))
    worst['L4']=max(worst['L4'],L4); worst['L3']=max(worst['L3'],L3); worst['spr']=min(worst['spr'],spr)
print('all sign conditions hold:',ok)
print('worst L4 %.2f  L3 %.2f  spread %.4f'%(float(worst['L4']),float(worst['L3']),float(worst['spr'])))
print('layer needs 0.53*L4 < V0, 0.53*L3 < V0, 0.53 < spread:', 0.53*float(worst['L4'])<V0, 0.53*float(worst['L3'])<V0, 0.53<float(worst['spr']))
