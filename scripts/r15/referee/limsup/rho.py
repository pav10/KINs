import sys; sys.path.insert(0,'.')
from kq import *
import sympy as sp
worst=[]
for r in range(0,9):
    U=10 if r%3 else 11; a=9
    P=runP(U,a,r); (h,g),(_,h2)=matP(P); c1=U*U-a*U-1
    mstar=pow(pow(U,r+1,c1),-1,c1)
    tof=lambda m:(h*m*m-(2*U-a))//c1
    if tof(mstar)%2==0: mstar+=c1
    hp=[p for p in sp.primefactors(h) if p<400]
    for p in list(sp.primerange(3,120))+hp:
        q=p*p; cnt=0
        for l in range(q):
            m=mstar+2*c1*l; t=tof(m); D=t*t+4*((t*g+h2)//h)
            if D%q==0: cnt+=1
        assert cnt<q,(r,p)
        worst.append((cnt/q,r,p,p in hp, c1%p==0))
worst.sort(reverse=True); print(worst[:8])
