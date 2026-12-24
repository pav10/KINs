"""A2+A1 configurations on the unit edge (s=1): roots v1,v2 (b=-1), v3 (b-orthogonal to both).
C = A2+A1, N = [[2j1,n,p],[n,2j2,q],[p,q,2j3]]; C + eps N totally PSD of rank<=2 <=> C^{-1}N has eigenvalues eps, eps', r in [0,m].
 tr: (4j1+4j2+2n)/3 + j3 = m + r ;  e2: (4 j1 j2 - n^2)/3 + j3 (4j1+4j2+2n)/3 - (p^2+pq+q^2)/3 = m r - 1 ;  det N = -6 r.
values j1, j2, j1+j2+n, j3.  Also A1^3 (three orthogonal roots, N_ij arbitrary integers) and A2 (pairs)."""
import sys, json, time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix"))
from math import isqrt
from fractions import Fraction as F
from fast import class_ids, valid
def search(m, ids, stop=4):
    cap=3*(m*m+2)*4
    hexrep={}
    L=isqrt(cap)+2
    for p in range(-L,L+1):
        for q in range(-L,L+1):
            v=p*p+p*q+q*q
            if v<=cap: hexrep.setdefault(v,[]).append((p,q))
    best=(0,0,None); nsol=0
    for j1 in range(m+1):
        for j2 in range(j1,m+1):
            # A2 frame: n with 4 a1 a2 - (-1+n eps)^2 totally >= 0 ; j12 = j1+j2+n in [0,m]
            for j12 in range(j2,m+1):
                n=j12-j1-j2
                trA=F(4*j1+4*j2+2*n,3); e2A=F(4*j1*j2-n*n,3)
                # 2x2 PSD check via eigenvalues of A-part in [eps', eps]: char poly x^2 - trA x + e2A; need f(eps)>=0,f(eps')>=0, eps'<= trA/2 <= eps
                # f(x)=x^2-trA x+e2A at roots of x^2-mx-1: f = (m-trA)x + 1+e2A ; both signs: need N((m-trA)eps+1+e2A)>=0 and trace>=0
                a=m-trA; b=1+e2A
                if not (b*b+a*b*m-a*a>=0 and 2*b+a*m>=0): continue
                if len({ids[j1],ids[j2],ids[j12]})+1<=best[0]: continue
                for j3 in range(m+1):
                    r=trA+j3-m
                    if r<0 or r>m: continue
                    R=3*(e2A+j3*trA-m*r+1)
                    if R<0 or R.denominator!=1: continue
                    for (p,q) in hexrep.get(int(R),()):
                        det=2*j1*(4*j2*j3-q*q)-n*(2*n*j3-p*q)+p*(n*q-2*j2*p)
                        if det!=-6*r: continue
                        nsol+=1
                        J=[j1,j2,j12,j3]
                        nc=len({ids[j] for j in J}); nv=len(set(J))
                        if (nc,nv)>best[:2]:
                            best=(nc,nv,dict(j=(j1,j2,j3),n=n,pq=(p,q),r=str(r),J=J))
                            if nc>=stop: return best,nsol,False
    return best,nsol,True
if __name__=='__main__':
    stop=int(sys.argv[3]) if len(sys.argv)>3 else 4
    for m in range(int(sys.argv[1]),int(sys.argv[2])+1):
        if not valid(m): continue
        t0=time.time(); ids=class_ids(m); best,nsol,complete=search(m,ids,stop)
        print(json.dumps(dict(m=m,D=(m*m+4 if m%2 else (m*m+4)//4),classes=best[0],values=best[1],w=best[2],nsol=nsol,complete=complete,sec=round(time.time()-t0,1))),flush=True)
