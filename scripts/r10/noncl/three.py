# Theorem 17.12 construction (scripts/r9/noncl/a2_check.py) on edges with given Q; exact evaluation of all roots.
import sys, math; sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from rqf import QF
from edge_nc import edges, delta_of
from lattice import enum_short_reduced, vec_value, Bform
Qt=int(sys.argv[1])
for D in map(int,sys.argv[2:]):
    es,s=edges(D)
    for nu,mu,u in es:
        if abs(int(mu.norm()))!=Qt: continue
        dl=delta_of(nu,mu); e1,e2=nu.emb(),mu.emb(); n1,n2=float(nu.norm()),float(mu.norm())
        ym,yp=sorted([-e1[0]/e2[0], -(n1/e1[0])/(n2/e2[0])])
        cs=[c for c in range(0,u+1) if c-ym>2/3**.5+1e-9 and yp-c>2/3**.5+1e-9]
        if not cs: continue
        c=cs[0]; a,b2,g=nu+mu*(c-1),-(nu+mu*c),nu+mu*(c+1); b=b2*F(1,2); G=[[a,b],[b,g]]
        assert (a*g-b*b).is_tot_pos()
        one,z=QF(D,1),QF(D,0); w=QF(D,F(1,2),F(1,2)) if D%4==1 else QF(D,0,1)
        basis=[(one,z),(w,z),(z,one),(z,w)]; G2=[[x*2 for x in r] for r in G]
        assert all(Bform(G,x,x).is_integral() for x in basis) and all(Bform(G2,x,y).is_integral() for x in basis for y in basis)
        T2=[[int((dl*Bform(G2,basis[i],basis[j])).trace()) for j in range(4)] for i in range(4)]
        vals={vec_value(D,G,basis,v) for _,v in enum_short_reduced(T2,2)}
        print(D,'Q',Qt,'u',u,'G',[[str(x) for x in r] for r in G],'values on edge:',sorted(str(v) for v in vals))
        break
