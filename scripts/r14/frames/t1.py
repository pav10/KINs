# check: a=b=c=1, P=(2,1^{2r+1},2): det M = y^2+3y+1, N(det)=((t+3)/h)^2; mirror identity; eps class
from lib import *
for r in [1,2,3,4,6]:
    P=[2]+[1]*(2*r+1)+[2]; h,g,h2,t0=tvals(P)
    for k in range(0,3):
        t=t0+k*h
        if t<3: continue
        d=run_data(P,t); y=d['y']
        ok1 = d['det']==y*y+3*y+QF(y.D,1,0)
        ok2 = d['det'].norm()==F(t+3,h)**2
        n=len(P); bt=d['beta']; eps=d['eps']
        ok3 = all(bt(n-1-i)==(eps*bt(i).conj())*((-1)**(i+1)) for i in range(-1,n+1))
        print(r,t,ok1,ok2,ok3, 'Trace eps', eps.trace()==t*h+2*g)
