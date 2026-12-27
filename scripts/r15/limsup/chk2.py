import os as _os
# checks for Thm R15.5 data: h odd, gcd(c1,h)=1, h = U^{2r+1}(U^2+1) mod c1, N_j(t*) != 0, D(t*) != 0
import sys; sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals
from fractions import Fraction as F
from math import gcd
from ov import runP
bad=0
for r in range(0,61):
    U=10 if r%3 else 11; a=9; i=1
    P=runP(U,a,r); h,g,h2,t0=tvals(P); c1=U*U-a*U-1
    if h%2==0 or gcd(h,c1)!=1 or (h-pow(U,2*r+1,c1)*(U*U+1))%c1: bad+=1; print('bad',r)
    ts=F(-(2*U-a),c1); n0=(ts*g+h2)/h
    if ts*ts+4*n0==0: bad+=1
    # sail points N(x) = A^2 (c - x0)(t - tau(c)): compute via continuants Q_k,N_k
    Q=[0,1]; N=[1,0]   # Q_{-1},Q_0 ; N_{-1},N_0
    for x in P: Q.append(x*Q[-1]+Q[-2]); N.append(x*N[-1]+N[-2])
    Qk=lambda k: Q[k+1]; Nk=lambda k: N[k+1]
    us=[P[2*j] for j in range(r+2)]
    pos=[U-a+i]+[i]*(r+1)
    for j in range(r+2):
        q=pos[j]; k=2*j
        A=Qk(k-1)+q*Qk(k); Nn=Nk(k-1)+q*Nk(k)
        # x = p - A y', p = tA + Nn ; N(x) = p^2 - t p A - n0 A^2
        p=ts*A+Nn; val=p*p-ts*p*A-n0*A*A
        if val==0: bad+=1; print('Nzero',r,j)
print('bad',bad)
