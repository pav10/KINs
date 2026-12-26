import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys
sys.path.insert(0,_R+'/scripts/r17/odd')
from gen import sail
from sympy import factorint
from math import isqrt
def mul(x,y,t,n0):
    a,b=x;c,d=y; return (a*c+b*d*n0, a*d+b*c+b*d*t)
def N(x,t,n0): a,b=x; return a*a+a*b*t-b*b*n0
cases=[([3,3],0,(1,0,3),[13,83,1203,23,43]),([1,2,2,1],1,(1,1,1),[25,45,105,165,325,1125,35,55]),([1,2,2,1],1,(0,0,2),[115,205,515,965,35]),
([10,4,4,10],0,(1,0,8),[4739,51045]),([2,1,2,2,1,2],2,(0,0,1),[781,3701,8665]),([4,1,1,4],1,(0,0,1),[551,2847,4815])]
for P,j,X,ts in cases:
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; al,mu,u=S['edges'][j]
    for t in ts:
        if (t*g+h2)%h: print('nonadm',t); continue
        n0=(t*g+h2)//h
        x1,a,x2=X
        G11=(al[0]+x1*mu[0],al[1]+x1*mu[1]); G22=(al[0]+x2*mu[0],al[1]+x2*mu[1]); G12=(a*mu[0],a*mu[1])
        d1=mul(G11,G22,t,n0); d2=mul(G12,G12,t,n0); det=(d1[0]-d2[0],d1[1]-d2[1])
        F=N(det,t,n0); f=factorint(F); m=1
        for p,e in f.items(): m*=p**(e//2)
        print(P,'E',j,'X',X,'t',t,'det',det,'F',F,'sq.div m',m,'m/sqrt t',round(m/t**0.5,3))
