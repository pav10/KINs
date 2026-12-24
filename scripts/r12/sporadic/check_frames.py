import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# (ii) brute-force frame enumeration vs predicted families F1/F2/F3 ; (iii) Gram-level search for 4-class configurations
import sys, itertools
from fastb import *
def predicted(A,q,n,B,elt):   # elt: list of (t,j,primed) for the P vertices
    cnt={}
    jm = n if A>1 else n-1
    for a,(t1,j1,p1) in enumerate(elt):
        for b,(t2,j2,p2) in enumerate(elt):
            if b<=a or j1==0 or j2==0: continue
            c=0
            if p1==p2:
                s=j1+j2
                if (t1+t2)%2==0:
                    if s%2==1:
                        i=(2*n+1-s)//2; r=n-2*i
                        if r>=0: c=q**r
                else:
                    if (s-n-1)%2==0 and s>=n+1: c=isqrt(B) if A>1 else q
                    if (s-n)%2==0 and s>=n and A==1: c=1
            cnt[a,b]=c
    return cnt
def run(A,q,n):
    r=frames(A,q,n,allpairs=False); v=r['v']; P=r['P']; C=r['C']; D=r['D']; g,gc,eta=r['g'],r['gc'],r['eta']; B=r['B']
    # identify elements
    elt=[]
    for x in v:
        f=None
        for t in (0,1,2):
            for j in range(0,n+1):
                if x==pw(eta,t)*pw(g,j): f=(t%2,j,False)
                elif j and x==pw(eta,t)*pw(gc,j): f=(t%2,j,True)   # eta^2 g'^j ~ g'^j
        assert f, "unidentified"
        elt.append(f)
    pred=predicted(A,q,n,B,elt)
    got={}
    for i,j,b,d in r['res']: got[i,j]=got.get((i,j),0)+1
    ok=True
    for key,c in pred.items():
        if C[key[0]]==C[key[1]]: continue
        if got.get(key,0)!=c: ok=False; print("  MISMATCH",key,elt[key[0]],elt[key[1]],"pred",c,"got",got.get(key,0))
    for key in got:
        if key not in pred: ok=False; print("  EXTRA",key)
    # Gram-level search
    bs={}
    for i,j,b,d in r['res']: bs.setdefault((i,j),[]).append(b); bs[i,j].append(-b)
    zero=QF(D,0)
    def B_(i,j):
        if i>j: i,j=j,i
        return [zero]+bs.get((i,j),[])
    byc={}
    for i in range(P):
        if v[i].norm()!=1: byc.setdefault(C[i],[]).append(i)
    def det3(i,j,k,bij,bjk,bik):
        return v[i]*v[j]*v[k]+bij*bjk*bik*2-v[i]*bjk*bjk-v[j]*bik*bik-v[k]*bij*bij
    best3=0; quad=[]
    cl=sorted(byc)
    trip=set()
    for ca,cb,cc in itertools.combinations(cl,3):
        for i in byc[ca]:
            for j in byc[cb]:
                for k in byc[cc]:
                    for bij in B_(i,j):
                        if bij==zero and False: pass
                        for bjk in B_(j,k):
                            for bik in B_(i,k):
                                dd=det3(i,j,k,bij,bjk,bik)
                                if dd.a==0 and dd.b==0: trip.add((i,j,k,(bij.a,bij.b),(bjk.a,bjk.b),(bik.a,bik.b)))
    # quadruples: all four triples consistent
    T=set((t[0],t[1],t[2]) for t in trip)
    nq=0
    if len(cl)==4:
        for i in byc[cl[0]]:
            for j in byc[cl[1]]:
                for k in byc[cl[2]]:
                    for l in byc[cl[3]]:
                        # need consistent b's: brute force
                        for bij in B_(i,j):
                          for bik in B_(i,k):
                            for bjk in B_(j,k):
                              dd=det3(i,j,k,bij,bjk,bik)
                              if not(dd.a==0 and dd.b==0): continue
                              for bil in B_(i,l):
                                for bjl in B_(j,l):
                                  dd=det3(i,j,l,bij,bjl,bil)
                                  if not(dd.a==0 and dd.b==0): continue
                                  for bkl in B_(k,l):
                                    d1=det3(i,k,l,bik,bkl,bil); d2=det3(j,k,l,bjk,bkl,bjl)
                                    if d1.a==0 and d1.b==0 and d2.a==0 and d2.b==0: nq+=1
    print("A,q,n=%d,%d,%d B=%d fund=%s frames=%d classification_ok=%s  rank2 triples=%d  rank2 4-class Gram configs=%d  [predict >0 iff %s]"%(A,q,n,B,r['ok'],len(r['res']),ok,len(trip),nq, (isqrt(B)**2==B) or (A==1 and n>=4)),flush=True)
for x in sys.argv[1:]:
    A,q,n=map(int,x.split(',')); run(A,q,n)
