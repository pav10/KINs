import sys; sys.path.insert(0,'.')
from cfscan import matP, shape
from math import isqrt
def cfdata(a,b,c,r,X,N=40,sign=1):
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g; sA=isqrt(A)
    Pp,Q=(g,h) if sign>0 else (-g,-h)
    pm,p=0,1; qm,q=1,0; res=[]
    for _ in range(N):
        aa=(Pp+sA)//Q if Q>0 else -((Pp+sA)//(-Q))-1
        pm,p=p,aa*p+pm; qm,q=q,aa*q+qm
        n=h*p*p-2*g*p*q+(h*c*c-a*g)*q*q
        res.append((aa,n))
        Pp=aa*Q-Pp; Q=(A-Pp*Pp)//Q
    return l,res
a,b,c,r=map(int,sys.argv[1:5]); W=eval(sys.argv[5]); sg=int(sys.argv[6])
for V in (1000,1001,1002,1003):
    l,res=cfdata(a,b,c,r,(V,)+tuple(W)+(V,),30,sg)
    print(V,'l=',l); print('  ',[x[0] for x in res]); print('  ',[x[1] for x in res])
