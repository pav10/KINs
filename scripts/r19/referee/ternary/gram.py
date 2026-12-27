import sys
from evl import *
from rqf import fundamental_unit
for D,a0,v in [(9422,97,(1,2,3)),(1243302,1115,(1,3,4))]:
    q=sum(x*x for x in v); c0=D-a0*a0; k=(1+c0)//q
    z,o=QF(D,0,0),QF(D,1,0); mu=QF(D,a0,1); mup=QF(D,a0,-1); eps,_=fundamental_unit(D)
    G=[[(o if i==j else z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
    g=[[mu*(1 if j==i else 0)+mup.inv()*(k*v[i]*v[j]) for j in range(3)] for i in range(3)]
    ok=all(bform(G,g[i],g[j])==mu*mu*(1 if i==j else 0)+(eps-mu*mu)*QF(D,v[i]*v[j],0)/QF(D,q,0) for i in range(3) for j in range(3))
    print(D,"gram ok",ok, "(eps-mu^2)/q integral:", ((eps-mu*mu)/QF(D,q,0)).is_integral())
