import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
sys.argv=sys.argv[:1]
from q import *
from sympy import factorint, nextprime
from sympy.ntheory.modular import crt
def K(seq):
    a,b=1,0
    for x in seq: a,b=a*x+b,a
    return a
def cf_omega(D,N):
    # omega=(1+sqrtD)/2 = (P+sqrtD)/Q, P=1,Q=2
    sd=isqrt(D); Pq,Q=1,2; out=[]
    for _ in range(N):
        a=(Pq+sd)//Q; out.append(a); Pq=a*Q-Pq; Q=(D-Pq*Pq)//Q
    return out
for r in (1,2,4,5,7,8,10):
    P=[2]+[1]*(2*r+1)+[2]; n=len(P)
    p,q,_,s=contin(P); h,g,h2=p,q,s
    t0=(-h2*pow(g,-1,h))%h
    def data(k):
        t=t0+k*h; n0=(t*g+h2)//h; return t,n0
    def norms(k):
        t,n0=data(k); Rg=R(t,n0); be=[(1,0),(0,1)]
        for x in P: be.append(Rg.add(Rg.sc(x,be[-1]),be[-2]))
        return Rg,[be[2*j] for j in range(0,r+3)]   # alpha_j = beta_{2j-1} = be[2j]
    Rg0,al0=norms(0); Rg1,al1=norms(1)
    J=list(range(1,(r+2)//2+1))    # one per mirror orbit
    sl={j:Rg1.norm(al1[j])-Rg0.norm(al0[j]) for j in range(1,r+2)}
    c0={j:Rg0.norm(al0[j]) for j in range(1,r+2)}
    mods=[];res=[]; ell={}
    pr=3
    for j in J:
        while True:
            pr=nextprime(pr)
            if any(sl[i]%pr==0 for i in sl) or h%pr==0: continue
            k0=(-c0[j]*pow(sl[j],-1,pr))%pr
            if any((sl[i]*k0+c0[i])%pr==0 for i in range(1,r+2) if sl[i]*c0[j]!=sl[j]*c0[i]): continue
            break
        # class mod pr^2 with exact valuation 1
        kk=k0+pr*1
        if (sl[j]*kk+c0[j])%(pr*pr)==0: kk=k0+2*pr
        ell[j]=pr; mods.append(pr*pr); res.append(kk%(pr*pr))
    # parity: t odd
    mods.append(2); res.append((1-t0)%2 if h%2 else 0)
    k0,M=crt(mods,res); k0=int(k0); M=int(M)
    found=0; tried=0
    k=k0
    while found<2:
        k+=M; tried+=1
        t,n0=data(k); D=t*t+4*n0
        A=h*t+2*g-2; B=A+4; h1=gcd(h,g-1); hh=gcd(h,g+1)
        fa=factorint(A//h1**2); fb=factorint(B//hh**2)
        if any(e>1 for e in fa.values()) or any(e>1 for e in fb.values()): continue
        assert D==(A//h1**2)*(B//hh**2) and D%4==1 and t%2==1
        found+=1
        cf=cf_omega(D,2*n+3)
        assert cf[1:n+2]==P+[t] and cf[n+2:2*n+3]==P+[t] and cf[0]==(t+1)//2
        Rg,al=norms(k)
        for j in J:
            N=Rg.norm(al[j]); assert N%ell[j]==0 and N%ell[j]**2!=0
            for i in J:
                if i!=j: assert Rg.norm(al[i])%ell[j]!=0
        # exact classes among all r+3 values of Thm R
        from thmR import checkR
        hyp,fl,pos,ok,vals,_=checkR(P,1,1,1,r,t,n0)
        assert hyp and fl and all(pos) and ok
        reps=[]
        for v in vals+[(1,0)]:
            if not any(sqclass_same(Rg,v,w) for w in reps): reps.append(v)
        cls_al=[]
        for j in range(1,r+2):
            if not any(sqclass_same(Rg,al[j],w) for w in cls_al): cls_al.append(al[j])
        print('r',r,'s',n+1,'ells',ell,'D',D,'squarefree, period ok; classes among alpha_1..r+1:',len(cls_al),'>=',(r+2)//2,'; among r+3 values:',len(reps)-0,'tried',tried,flush=True)
