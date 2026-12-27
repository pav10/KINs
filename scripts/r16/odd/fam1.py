import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# test: pi = rho^(2k) psi^2 = x + z rho (c=1, rho^2 = a rho + 1); t = z + a, n0 = x + 1: N(det G_S) = N(pi) = N(psi)^2 automatically.
# question: is the CF period of y=(t+sqrt(t^2+4n0))/2 short and of the form (L^rev, mid, L, t)?
import sys
sys.path.insert(0,_R+'/src')
from math import isqrt
def mul(u,v,a):  # (u0+u1 rho)(v0+v1 rho), rho^2 = a rho + 1
    return (u[0]*v[0]+u[1]*v[1], u[0]*v[1]+u[1]*v[0]+a*u[1]*v[1])
def cfper(t,n0):
    # CF of y = (t + sqrt D)/2, D = t^2+4n0 ; use (P + sqrt D)/Q form with Q | D - P^2
    D=t*t+4*n0; sD=isqrt(D)
    P,Q=t,2
    out=[]; seen={}
    for i in range(4000):
        q=(P+sD)//Q if Q>0 else None
        key=(P,Q)
        if key in seen: return out[seen[key]:],D
        seen[key]=len(out); out.append(q)
        P=q*Q-P; Q=(D-P*P)//Q
    return None,D
a=int(sys.argv[1]); k=int(sys.argv[2])
rho2k=(1,0)
for _ in range(2*k): rho2k=mul(rho2k,(0,1),a)
for p in range(-6,7):
  for q in range(-6,7):
    psi=(p,q); pi=mul(rho2k,mul(psi,psi,a),a)
    x,z=pi; t=z+a; n0=x+1
    if t<=0 or n0<=0 or t%2==0 or n0>=t: continue
    per,D=cfper(t,n0)
    if per is None: continue
    print(p,q,'t',t,'n0',n0,'s',len(per),per[:40])
