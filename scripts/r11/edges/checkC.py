"""Sanity check of Theorem C (visibility): every lattice of the model, every edge E, X non-scalar:
d = det(al I + mu X) satisfies delta*sqrt(d) + delta'*sqrt(d') < 1; and if d is a unit it is not a square
(=> no primitive frames on free unimodular lattices when N(eps) = -1)."""
import sys, math
sys.path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from edgemodel import *
nX=0; nunit=0; worst=0; bad=0
for D in range(2,400):
    r=int(D**.5)
    if r*r==D or any(D%(p*p)==0 for p in range(2,r+1)): continue
    fld=field(D); sD=math.sqrt(D)
    for e in fld['edges']:
        for x1,x2,a in X_iter(e):
            if x1==x2 and a==0: continue
            al,mu=e['al'],e['mu']
            d=(al+x1*mu)*(al+x2*mu)-a*a*mu*mu
            dl=e['dlt']
            A=dl*dl*d; tr=A.trace(); nm=A.norm()
            ok = tr<1 and 4*nm<(1-tr)**2
            nX+=1
            if not ok: bad+=1; print('VIOL',D,x1,x2,a)
            if d.norm()==1:
                nunit+=1
                r=d.sqrt_in_K()
                if r is not None and (r.is_tot_pos() or (-r).is_tot_pos()): bad+=1; print('BAD unit',D,x1,x2,a,d)
print('frames',nX,'unit-det frames',nunit,'violations',bad)
