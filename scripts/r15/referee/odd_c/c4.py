import sys; sys.path.insert(0,'.')
import c3, cert
from cert import run, continuants
from sympy import factorint
S=[[1,3],[3,8]]
for (r,V,W) in [(1,10,[]),(2,10,[]),(2,11,[]),(1,10,[10,10])]:
    P=[9]*(2*r+1)+[V]+W+[V]+[9]*(2*r+1); n=len(P); cc=n//2
    h,g,_,h2=continuants(P); assert h%2==1
    t0=(-h2*pow(g,-1,h))%h
    got=0
    for k in range(0,60):
        t=t0+k*h
        if t%2==0 or t<=11: continue
        d=t*t+4*((t*g+h2)//h)
        if any(e>1 for e in factorint(d,limit=10**6).values()): continue
        res=run(P,t,cc-r,1,S,f"r={r} V={V} W={W}")
        # also N(det) formula of C5
        n0=(t*g+h2)//h; x=n0-1; z=t-9
        res['C5_formula_ok']= int(res['Ndet'])==x*x+9*x*z-z*z
        print(res,flush=True); got+=1
        if got>=2: break
