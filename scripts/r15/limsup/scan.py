import os as _os
"""For (U,a,r) list members t = t0 + k h with J = m^2 (m <= mmax), t odd; certify first `want` with D squarefree."""
import sys, json, time
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals
from ov import runP, analyse, Xs
from cert import cert
from sympy import factorint
from math import isqrt
U,a,r,want=map(int,sys.argv[1:5]); i,mX=Xs(a)[0]
P=runP(U,a,r); h,g,h2,t0=tvals(P); c1=U*U-a*U-1
J0=(c1*t0+2*U-a)//h
got=0; m=1
while got<want and m<400:
    m+=1
    if (m*m-J0)%c1 or m*m<J0: continue
    k=(m*m-J0)//c1; t=t0+k*h
    if t%2==0 or t<=U: continue
    tt=time.time()
    c=cert(U,a,r,i,mX,t)
    if not c['squarefree']: print('nonsqf m=',m,flush=True); continue
    A=analyse(U,a,r,i,mX,t,m)
    c.update(R1_classes=A['classes'],per_edge=A['per_edge'],sec=round(time.time()-tt,1))
    c['D']=str(c['D'])
    print(json.dumps(c),flush=True); got+=1
