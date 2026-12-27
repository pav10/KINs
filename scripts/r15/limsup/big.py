import os as _os
"""Large-s certificates: (U,a,r) -> first members with J = m^2, D squarefree (PARI factorisation of
ht+2g-2, ht+2g+2, primes proven by isprime), then cert.py (independent) and exact_sq_classes (R1)."""
import sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
from lib import tvals
import cert as C
from ov import runP, analyse, Xs
def vfac(n):
    f=pari.factor(n); out={}
    for p,e in zip(f[0],f[1]):
        p=int(p); assert pari.isprime(p) ; out[p]=out.get(p,0)+int(e)
    return out
def sqf(h,g,t):
    A=h*t+2*g-2; B=h*t+2*g+2
    fa,fb,fh=vfac(A),vfac(B),vfac(h)
    for p in set(fa)|set(fb):
        if fa.get(p,0)+fb.get(p,0)-2*fh.get(p,0)>=2: return False
    return True
U,a,r,want=map(int,sys.argv[1:5]); i,mX=Xs(a)[0]
P=runP(U,a,r); h,g,h2,t0=tvals(P); c1=U*U-a*U-1; J0=(c1*t0+2*U-a)//h
got=0; m=1
C.factorint=lambda D: {1:1}   # squarefreeness is decided here by PARI instead
while got<want and m<2000:
    m+=1
    if (m*m-J0)%c1 or m*m<J0: continue
    k=(m*m-J0)//c1; t=t0+k*h
    if t%2==0 or t<=U: continue
    tt=time.time()
    if not sqf(h,g,t): print('nonsqf m=',m,flush=True); continue
    c=C.cert(U,a,r,i,mX,t); c['squarefree']='PARI'
    A=analyse(U,a,r,i,mX,t,m)
    c.update(R1_classes=A['classes'],R1_per_edge_min=min(A['per_edge']),nedges=len(A['per_edge']),sec=round(time.time()-tt,1))
    c['D']=str(c['D'])
    print(json.dumps(c),flush=True); got+=1
