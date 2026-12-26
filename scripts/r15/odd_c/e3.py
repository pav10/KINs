import sys, time; sys.path.insert(0,'.')
from olib import *
from math import isqrt
from sympy import factorint
def cfy(t,n0,N=200):
    # CF of y=(t+sqrt(t^2+4n0))/2 exactly via (P+sqrt D)/Q
    D=t*t+4*n0; P,Q=t,2; out=[]; seen={}
    r=isqrt(D)
    while (P,Q) not in seen:
        seen[(P,Q)]=len(out)
        aa=(P+r)//Q if Q>0 else None
        out.append(aa); P=aa*Q-P; Q=(D-P*P)//Q
    st=seen[(P,Q)]
    return out[:st], out[st:]
for a in (3,4,5,6,7,8,9,10,11):
    F=[0,1]
    for _ in range(40): F.append(a*F[-1]+F[-2])
    for k in range(1,7):
        t=a+F[2*k]; n0=1+F[2*k-1]
        pre,per=cfy(t,n0)
        D=t*t+4*n0
        print(a,k,"t",t,"n0",n0,"per",per[:60] if len(per)<60 else (per[:20],'...',len(per)),"pre",pre)
