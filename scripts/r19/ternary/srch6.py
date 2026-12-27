"""s = SPER fields (D = 2,3 mod 4, squarefree) with x_t = 1 + t(a0+sqrt D) in {1,eps}K^2, t in T3 (3 distinct pos squares), t < u1."""
import sys
from math import isqrt
from srch1h import sqf, issq, sqK, T3
lo,hi,SPER=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
for D in range(lo,hi):
    if D%4 in (0,1): continue
    a0=isqrt(D); c0=D-a0*a0
    if c0==0 or (2*a0)//c0<15: continue
    m,d,a=0,1,a0; C=[a0]
    while len(C)<=SPER+1:
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; C.append(a)
        if a==2*a0: break
    if len(C)-1!=SPER or C[-1]!=2*a0: continue
    if not sqf(D): continue
    s=SPER; u1=C[1]
    p0,q0,p1,q1=1,0,C[0],1
    for i in range(1,s):
        p0,q0,p1,q1=p1,q1,C[i]*p1+p0,C[i]*q1+q0
    ep,eq=p1,q1
    for t in range(14,u1):
        if t not in T3: continue
        x,y=1+t*a0,t
        if issq(x*x-y*y*D) is None: continue
        r=sqK(x,y,D); u='1'
        if not r:
            r=sqK(x*ep-y*eq*D, y*ep-x*eq, D); u='eps'
        if r: print(D,s,C,t,u,r,r[0]**2-r[1]**2*D,flush=True)
