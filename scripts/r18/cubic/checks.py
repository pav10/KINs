import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""R18 uniform-in-m checks (periodicity in m of (u,v) mod p^e): local densities at p=2,3,11; Delta != 0; Prop C formula."""
import sympy as sp
from fractions import Fraction as Fr
from family import U,V,A_,B_,C_,K_,E_, data, coeffs, fib
from math import gcd, lcm
def pisano(M):
    a,b,k=0,1,0
    while True:
        a,b=b,(a+b)%M; k+=1
        if (a,b)==(0,1): return k
def uv_mod(m,M):
    a,b=0,1
    for _ in range(m): a,b=b,(a+b)%M
    return b, a  # (u,v)=(F_{m-1},F_m) mod M -> careful
def fibpair(m,M):
    a,b=0,1   # F_0,F_1
    for _ in range(m-1): a,b=b,(a+b)%M
    return a,b  # F_{m-1},F_m
# 1. local densities at p in {2,3,11}: exists j mod p^2 with p^2 not | j*l(j)*Quad(j)  (p does not divide v for m=5 mod 6)
for p in (2,3,11):
    M=p*p; per=lcm(6,pisano(M))
    worst=1
    for m in range(5,5+per,6):
        u,v=fibpair(m,M); assert v%p!=0
        sub={U:u,V:v}
        a=int(A_.subs(sub))%M; b=int(B_.subs(sub))%M; c=int(C_.subs(sub))%M; W=(3*u+2*v)%M
        good=sum(1 for j in range(M) if (j*(u*u*W*W*j-4)*(a*j*j+b*j+c))%M!=0)
        worst=min(worst,good/M)
    print(f'p={p}: period {per}, min over m=5 mod 6 of density(p^2 not| D) = {worst:.4f}')
# 2. Delta = b^2-4ac != 0 for all m=5 mod 6: find prime q with Delta mod q != 0 on a full period
Dl=sp.expand(B_**2-4*A_*C_)
for q in (7,13,17,19,23,29,31):
    per=lcm(6,pisano(q)); ok=True
    for m in range(5,5+per,6):
        u,v=fibpair(m,q)
        if int(Dl.subs({U:u,V:v}))%q==0: ok=False; break
    print('Delta mod',q,'nonzero for all m=5 mod 6:',ok)
    if ok: break
# 3. Prop C formula and monotonicity of rho_k=b_k/a_k, k=1..K, K=floor(log_lam(v)/4)
import math
lam=(1+5**.5)/2
for m in range(11,400,6):
    d=data(m); v,u,E,kap=d['v'],d['u'],d['E'],d['kap']
    F=[0,1]
    for i in range(2*m+5): F.append(F[-1]+F[-2])
    Fm=lambda i: F[i] if i>=0 else (1 if (-i)%2==1 else -1)*F[-i]
    K=int(math.log(v)/math.log(lam)/4)
    rho=[]
    for k in range(0,K+1):
        va=Fm(2*k+1)*(v*v*kap+Fm(2*k)*(v*u*u*Fm(2*k-2)+E*Fm(2*k))); vb=Fm(2*k)**2*Fm(m-1-2*k)
        rho.append(Fr(vb,va))
    assert all(rho[i]<rho[i+1] for i in range(K)), m
print('rho_k strictly increasing on 0..floor(log_lam v /4) for m=11..395 (m=5 mod 6)')
# 4. Prop C norm formula: N(gamma p_k) = n1*(a_k j + b_k), v a_k, v b_k as above  (exact, small m)
import sys
sys.path.insert(0,(_R + '/scripts/r17/referee/cubic'))
from aud17 import Field
for m in (11,17):
    d=data(m); v,u,E,kap=d['v'],d['u'],d['E'],d['kap']
    j=(v+1)//2+3*v; cf,n1,n=coeffs(d,j); K=Field(list(cf))
    zeta=[Fr(u),Fr(v),Fr(0)]; pm1=[Fr(-1),Fr(1),Fr(0)]; gam=K.inv(K.mul(zeta,pm1))
    F=[0,1]
    for i in range(2*m+5): F.append(F[-1]+F[-2])
    Fm=lambda i: F[i] if i>=0 else (1 if (-i)%2==1 else -1)*F[-i]
    for k in range(0,6):
        pk=[Fr(Fm(2*k-1)),Fr(Fm(2*k)),Fr(0)]
        N=K.norm(K.mul(gam,pk))
        va=Fm(2*k+1)*(v*v*kap+Fm(2*k)*(v*u*u*Fm(2*k-2)+E*Fm(2*k))); vb=Fm(2*k)**2*Fm(m-1-2*k)
        assert N==n1*Fr(va*j+vb,v), (m,k)
print('Prop C norm formula verified (m=11,17, k=0..5)')
