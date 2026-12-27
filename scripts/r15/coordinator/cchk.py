import os as _os
# Coordinator's check of the R14 "frame lattice" claims, using repo code only (edgemodel.field, lattice.exact_sq_classes),
# none of the agent's scripts.  Usage: chk.py D a i m
import sys, os, time
R=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")
for p in ('scripts/r11/edges','scripts/r13/runs','src'): sys.path.insert(0, os.path.join(R,p))
from edgemodel import field
from lattice import exact_sq_classes
from rqf import QF
from flist import cf_period
from runs import runs
from sympy import factorint
D,b,c,i,m=map(int,sys.argv[1:6]); a=b*c*c
assert m*m==1+i*(b*c-i)
sqf = all(e==1 for e in factorint(D).values()) if D < 10**30 else None
cf=cf_period(D); s=len(cf); r,aa,bb,st=runs(cf); fld=field(D)
assert aa==a and bb==b, (r,aa,bb)
e=fld['edges'][st]; al,mu=e['al'],e['mu']
q=lambda k: QF(D,k,0)
G=[[al+q(c*i)*mu, q(c*m)*mu],[q(c*m)*mu, al+q(c*(b*c-i))*mu]]
det=G[0][0]*G[1][1]-G[0][1]*G[0][1]
one=q(1); z=q(0); th=fld['th']
t=time.time(); cl,pe=exact_sq_classes(D,G,[(one,z),(z,one),(th,z),(z,th)])
print(dict(D=D,s=s,cf=cf,run=(r,a),squarefree=sqf,det_totpos=det.is_tot_pos(),Ndet=det.norm(),
           classes=len(cl),edges_with_2=sum(1 for x in pe if x==2),per_edge=pe,sec=round(time.time()-t,1)))
