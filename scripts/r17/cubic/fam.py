"""Twisted cubic run family (a = 1).  Parameters: even i, e1 (e1*F_i = -2 mod F_{i+1}), J >= 0.
v = 1 + e1 F_{i+2}, w = (v^2-1)/(e1 F_{i+1}), Q0 = w^2 - w v - v^2 (< 0), u = w - v,
c1 = c1_0 + J|Q0| with Q0 | (v - c1 w) v - 1, n1 = ((v - c1 w) v - 1)/(Q0 w), n = n1 v.
F = n (x^2-xy-y^2)(x-y) + (c1 x + (1-c1) y) y^2,  zeta = u + v psi."""
from math import gcd
import sympy as sp
def fib(N):
    F=[0,1]
    while len(F)<N+3: F.append(F[-1]+F[-2])
    return F
def params(i,e1,J=0):
    F=fib(i+5)
    assert (e1*F[i]+2)%F[i+1]==0
    v=1+e1*F[i+2]; assert (v*v-1)%(e1*F[i+1])==0
    w=(v*v-1)//(e1*F[i+1]); Q0=w*w-w*v-v*v; u=w-v
    M=-Q0; assert M>0, 'Q0 must be negative'
    # c1: (v - c1 w) v = 1 mod M  ->  c1 = (v - v^{-1}) w^{-1} mod M
    c10=((v-pow(v,-1,M))*pow(w,-1,M))%M
    if c10==0: c10=M
    c1=c10+J*M
    num=(v-c1*w)*v-1; assert num%(Q0*w)==0
    n1=num//(Q0*w); n=n1*v
    return dict(i=i,e1=e1,J=J,v=v,w=w,u=u,Q0=Q0,c1=c1,c0=1-c1,n1=n1,n=n)
def Fform(P,X,Y):
    n,c1,c0=P['n'],P['c1'],P['c0']
    return n*(X*X-X*Y-Y*Y)*(X-Y)+(c1*X+c0*Y)*Y*Y
def e1s(i,count=5,start=1):
    F=fib(i+5); e0=(-2*pow(F[i],-1,F[i+1]))%F[i+1]
    out=[]; e=e0
    while len(out)<count:
        if e>=start:
            try: params(i,e); out.append(e)
            except AssertionError: pass
        e+=F[i+1]
    return out
if __name__=='__main__':
    for i in (4,6,8,10):
        for e1 in e1s(i,3):
            P=params(i,e1)
            ok=Fform(P,-P['u'],P['v'])==P['v']
            X=sp.symbols('X'); G=sp.expand(Fform(P,1-P['u']*X,P['v']*X))
            Gp=sp.Poly(G,X); co=Gp.all_coeffs()
            integ=all(c%P['v']==0 for c in co) and co[0]//P['v']==1
            print(i,e1,{k:P[k] for k in ('v','w','Q0','c1','n1','n')},'F(-u,v)=v',ok,'1/zeta integral',integ)
