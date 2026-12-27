import math,sys
from sympy import factorint
def K(*a):
    p,q=1,0
    for x in a: p,q=p*x+q,p
    return p
for D in [7431443,143905631,330369423,182521703,460791703,647400155,78642363,471413243,1194120795,31990790,88003914]:
    r=math.isqrt(D); m,d,a=0,1,r; cf=[]
    while True:
        m=d*a-m; d=(D-m*m)//d; a=(r+m)//d; cf.append(a)
        if a==2*r: break
    u1,u2,u3=cf[:3]
    sqf=all(e==1 for e in factorint(D).values())
    mu0=(r,1); b1=(1+u1*r,u1); mu1=(mu0[0]+u2*b1[0],mu0[1]+u2*b1[1])
    Q0=D-r*r; Q1=-(mu1[0]**2-D*mu1[1]**2)
    print(D,D%4,sqf,len(cf),cf[:5],"SB",K(u1,u2,u3,u2)<Q0 and 1+u1*u2<Q1,K(u1,u2,u3,u2),Q0,1+u1*u2,Q1, "Q>1",Q0>1 and Q1>1)
