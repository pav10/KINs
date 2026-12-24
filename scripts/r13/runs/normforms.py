import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Check (Lemma N): for P fixed and t = t0 + k h, the norms of the convergent elements beta_i = p_i - q_i y'
are linear in k:  N_i = q_i^2 [ c_i (t + c_i) - n0 ],  n0=(t g + h2)/h,  with root t*_i; roots distinct unless i+i'=n-1."""
from fractions import Fraction as F
from construct import runP
import sys
for r in range(1,15):
    P=runP(2,1,1,r); n=len(P)
    # continuants
    p,q,rr,s=1,0,0,1
    for x in P: p,q,rr,s=p*x+q,p,rr*x+s,rr
    h,g,h2=p,q,s           # x=[0;P]=g/h, h*h2-g^2=+-1
    assert abs(h*h2-g*g)==1
    t0=(-h2*pow(g,-1,h))%h
    roots={}
    for i in range(1,n):
        # c_i = [0;P_1..P_i] = num/den
        a_,b_=1,0; c_,d_=0,1   # convergents of [0;P1..]: use standard recurrences
        pn,pd=0,1; qn,qd=1,0   # p_{-1}/q_{-1} style: value [0;P] -> numer N_k, denom Q_k
        Nk_2,Nk_1=1,0; Qk_2,Qk_1=0,1
        for x in P[:i]:
            Nk_2,Nk_1=Nk_1,x*Nk_1+Nk_2; Qk_2,Qk_1=Qk_1,x*Qk_1+Qk_2
        c=F(Nk_1,Qk_1); qi=Qk_1
        # N_i(t) = qi^2 [ c (t+c) - (t g + h2)/h ]
        A=qi*qi*(c-F(g,h)); B=qi*qi*(c*c-F(h2,h))
        vals=[]
        for k in range(1,4):
            t=t0+k*h; v=A*t+B; assert v.denominator==1
            # direct: beta_i = p_i - q_i y', N = p^2 - t p q - n0 q^2
            pi=t*qi+Nk_1; n0=(t*g+h2)//h
            assert pi*pi-t*pi*qi-n0*qi*qi==v
            vals.append(int(v))
        assert A!=0
        roots[i]=-B/A
    for i in roots:
        for j in roots:
            if i<j: assert (roots[i]==roots[j])==(i+j==n-1),(r,i,j)
    print('r',r,'n',n,'h odd',h%2==1,'r%3',r%3,'ok: linear norms, roots distinct off the mirror')
