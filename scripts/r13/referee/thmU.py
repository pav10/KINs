import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
from q import *
from thmR import checkR
from fractions import Fraction as F
from sympy import factorint, primerange, isprime
def K(seq):
    a,b=1,0
    for x in seq: a,b=a*x+b,a
    return a
for r in range(1,16):
    P=[2]+[1]*(2*r+1)+[2]; n=len(P)
    p,q,_,s=contin(P); h,g,h2=p,q,s
    assert h*h2-g*g==-1
    assert (h%2==1)==(r%3!=0),(r,h)
    t0=(-h2*pow(g,-1,h))%h
    f=[K(P[:i]) for i in range(n+1)]
    assert all(f[i]<f[i+1] for i in range(n))
    # linear forms in k (t=t0+k h): N(beta_i) = s_i k + c_i
    forms={}
    for i in range(0,n):
        Ni=K(P[1:i]) if i>=1 else 0; Qi=f[i]      # [0;P1..Pi]=Ni/Qi
        if i==0: Ni,Qi=0,1
        vals=[]
        for k in (1,2,3):
            t=t0+k*h; n0=(t*g+h2)//h; pi=t*Qi+Ni
            vals.append(pi*pi-t*pi*Qi-n0*Qi*Qi)
        sl=vals[1]-vals[0]; assert vals[2]-vals[1]==sl
        assert abs(sl)==f[i]*f[n-1-i],(r,i)
        forms[i]=(sl,vals[0]-sl)   # value at k
    roots={i:F(-forms[i][1],forms[i][0]) for i in forms}
    for i in forms:
        for j in forms:
            if i<j: assert (roots[i]==roots[j])==(i+j==n-1),(r,i,j)
            if i<j and i+j==n-1: assert forms[i]==forms[j]
    # D as product of two linear forms in k
    h1=gcd(h,g-1); hh2=gcd(h,g+1)
    if h%2==1:
        assert h1*hh2==h and gcd(h1,hh2)==1,(r,h,h1,hh2)
        for k in range(0,50):
            t=t0+k*h
            n0=(t*g+h2)//h; D=t*t+4*n0
            A=h*t+2*g-2; B=A+4
            assert A%(h1*h1)==0 and B%(hh2*hh2)==0 and D==(A//h1**2)*(B//hh2**2)
            if t%2: assert gcd(A,B)==1 and D%4==1
        # no fixed square divisor on t odd: for each prime p<200 or p|h, some k (t odd) with p^2 !| D
        ps=set(primerange(2,60))|set(factorint(h).keys())
        for p_ in ps:
            ok=False
            for k in range(2*p_*p_):
                t=t0+k*h
                if t%2==0: continue
                D=t*t+4*((t*g+h2)//h)
                if D%(p_*p_): ok=True;break
            assert ok,(r,p_)
        # which root coincides with D-factor roots
        rA=F(-(h*t0+2*g-2),h*h); rB=F(-(h*t0+2*g+2),h*h)
        co=[i for i in forms if roots[i] in (rA,rB)]
    else: co='h even'
    print('r',r,'n',n,'h',h,'h odd',h%2==1,'norm-root = D-root at i=',co, 'distinct odd-i forms:',len({forms[i] for i in range(1,n,2)}), 'ceil((r+1)/2)=',(r+2)//2)
