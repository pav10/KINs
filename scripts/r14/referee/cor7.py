import json
from math import gcd
from sympy import factorint, nextprime
from sympy.ntheory.modular import crt
from qa import *
from senum import classes
for r in [1,2,4,5]:
    P=[2]+[1]*(2*r+1)+[2]; n=len(P); h=cont(P); assert h%2
    t0=t0_of(P); g=matP(P)[0][1]; h1,h2p=gcd(h,g-1),gcd(h,g+1)
    def vals(k):
        K,_=field_of(P,t0+k*h); B=betas(K,P,n+3)
        v=[K.add(B[-1],B[0])]+[B[2*j-1] for j in range(1,r+2)]+[K.add(B[2*r+1],B[2*r+2])]
        return K,v
    K0,v0=vals(0);K1,v1=vals(1)
    forms=[(K0.norm(x),K1.norm(y)-K0.norm(x)) for x,y in zip(v0,v1)]
    L1=((h*t0+2*g-2)//h1**2,h*h//h1**2); L2=((h*t0+2*g+2)//h2p**2,h*h//h2p**2)
    reps=list(range((r+3+1)//2))   # j=0..: pair j <-> r+2-j ; middle if r even
    mods=[2]; rems=[(1-t0)%2]; ell=2000; used=[]
    for j in reps:
        f=forms[j]
        mid = (j==r+2-j)
        target = None
        if mid:
            # norm = c^2 * L ; find which L proportional
            for L in (L1,L2):
                if f[0]*L[1]==f[1]*L[0]: target=L
            assert target
        while True:
            ell=int(nextprime(ell))
            ok = all((F[0]*G[1]-F[1]*G[0])%ell for F in forms+[L1,L2] for G in forms+[L1,L2] if (F[0]*G[1]-F[1]*G[0])!=0)
            if ok and (2*h*f[1])%ell: break
        T = target if mid else f
        mods.append(ell*ell); rems.append(((ell-T[0])*pow(T[1],-1,ell*ell))%(ell*ell)); used.append(ell)
    k0,M=crt(mods,rems); k=int(k0); M=int(M); found=0
    while found<2:
        a1=L1[0]+L1[1]*k; a2=L2[0]+L2[1]*k
        if all(e==1 for e in list(factorint(a1).values())+list(factorint(a2).values())):
            K,v=vals(k); found+=1
            print(dict(r=r,k_digits=len(str(k)),ells=used,values=len(v),classes=len(classes(K,v,K.Dy))),flush=True)
        k+=M
