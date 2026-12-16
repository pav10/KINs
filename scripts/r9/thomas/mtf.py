import sys, time
from th import *
for a in map(int, sys.argv[1:]):
    t0=time.time(); K=Field(a); rho=K.rho; phi=K.b-rho
    O=R7.Order(K.pol,[pari('1'),pari('y'),pari('y^2')])
    bad=[]; bad2=[]
    for c in range(a):
        for v in range(a+3):
            x=1+phi*(c+v*rho)
            m,_=O.min_trace(rho*x, t0=a+1)
            m2,_=O.min_trace(rho*rho*x, t0=a+1)
            if m!=min(1+c,a+4-v): bad.append((c,v,m))
            if m2!=min(1+c,a+4-v): bad2.append((c,v,m2))
    d0=(a*rho**2-(3*a*a+3*a-1)*rho+2*a**3+3*a*a-a-1)/pari.deriv(K.pol)
    print(a, 'index',K.index,'formula mismatches u=1:',bad,' u=2:',bad2, 'delta0 tp', K.tp(d0), [int(pari.trace(d0*z)) for z in (rho, rho*phi, rho*rho*phi)], round(time.time()-t0,1), flush=True)
