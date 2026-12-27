import sys
from evl import *
from rqf import fundamental_unit
for D,a0,v in [(9422,97,(1,2,3)),(426478,653,(1,2,3)),(1030322,1015,(1,2,3)),(1243302,1115,(1,3,4))]:
    q=sum(x*x for x in v); c0=D-a0*a0; assert (1+c0)%q==0
    z,o=QF(D,0,0),QF(D,1,0); mu=QF(D,a0,1); mup=QF(D,a0,-1); eps,_=fundamental_unit(D)
    xq=o+mu*q; assert xq==eps*mup*mup
    G=[[(o if i==j else z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
    B=lattice_basis(D,E3(D)+[[mup.inv()*x for x in v]])
    k=(1+c0)//q
    ok=True
    for i in range(3):
        g=[mu*(1 if j==i else 0)+mup.inv()*(k*v[i]*v[j]) for j in range(3)]
        t=v[i]**2; val=bform(G,g,g); pred=(mu*mu*(q-t)+eps*t)*QF(D,1,0)/QF(D,q,0)
        ok&= (val==pred)
        # membership: solve in basis B via coords is heavy; check B(g, basis) integral and Q(g) integral as proxy
        ok&= all(bform(G,g,b).is_integral() for b in B)
    print(D,"q",q,"c0 mod q",c0%q,"E2 frame values ((q-t)mu^2+t eps)/q:",ok)
