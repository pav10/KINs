import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Exact decision of S(K,2) == kappa_sq(K) (kappa >= 3) by the Gram-configuration criterion:
   S = kappa  <=>  there are NON-UNIT indecomposables a_c, one in each square class c, each taken mod (O^x)^2,
   and b_{cc'} in O with (b_{cc'}) (diag a_c) a positive semidefinite matrix of rank 2.
   (=>: Thm 17.8 + rescale each vector by a unit.  <=: M = sum O x_c is a classical binary lattice.)
   Pruning (N7): in such a configuration orthogonality is a matching, so each a_c has b != 0 frames into >= kappa-2 other classes."""
import sys, itertools, time
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from fractions import Fraction as F
from rqf import QF, cf_quadratic
from gram import omega
from complete import FieldData
import mpmath as mp
def tp(x):
    if x.a==0 and x.b==0: return 0
    return 1 if (x.a>0 and x.norm()>0) else -1
class Fld:
    def __init__(s,D,fd=None):
        s.D=D; s.fd=fd or FieldData(D); fd=s.fd
        big=max([abs(r.a.numerator)+abs(r.b.numerator) for r in fd.reps]+[10])
        mp.mp.dps=2*len(str(big))+40
        s.sD=mp.sqrt(D); s.w=omega(D); s.one=QF(D,1)
        s.w1=s.emb(s.w); 
        s.R=fd.reps; s.cls=fd.class_of; s.kappa=len(fd.class_reps)
        s.E=[s.emb(r) for r in s.R]
        s.cache={}
    def emb(s,x):
        a=mp.mpf(x.a.numerator)/x.a.denominator; b=mp.mpf(x.b.numerator)/x.b.denominator
        return (a+b*s.sD,a-b*s.sD)
    def adm(s,i,j):
        """all b != 0 up to sign with R[i]R[j]-b^2 >> 0"""
        if i>j: i,j=j,i
        if (i,j) in s.cache: return s.cache[i,j]
        P1=s.E[i][0]*s.E[j][0]; P2=s.E[i][1]*s.E[j][1]
        s1,s2=1/mp.sqrt(P1),1/mp.sqrt(P2)
        u=(s1,s2,1,0); v=(s.w1[0]*s1,s.w1[1]*s2,0,1)
        dot=lambda x,y: x[0]*y[0]+x[1]*y[1]
        while True:
            if dot(u,u)>dot(v,v): u,v=v,u
            rr=dot(u,v)/dot(u,u)
            if abs(rr)<=mp.mpf('0.5000001'): break
            m=int(mp.nint(rr))
            v=(v[0]-m*u[0],v[1]-m*u[1],v[2]-m*u[2],v[3]-m*u[3])
        nu,nv=dot(u,u),dot(v,v)
        X=int(mp.sqrt(mp.mpf(8)/3/nu))+2; Y=int(mp.sqrt(mp.mpf(8)/3/nv))+2
        Pi=s.R[i]*s.R[j]; out=[]
        lim=1+mp.mpf(10)**(-10)
        for y in range(0,Y+1):
            c0=(y*v[0],y*v[1])
            # x range from first coordinate: |c0[0]+x u0|<1
            for x in range(-X,X+1):
                if y==0 and x<=0: continue
                if abs(c0[0]+x*u[0])>lim or abs(c0[1]+x*u[1])>lim: continue
                b=s.one*(x*u[2]+y*v[2])+s.w*(x*u[3]+y*v[3])
                if tp(Pi-b*b)==1: out.append(b)
        s.cache[i,j]=out
        return out
def decide(D,fd=None,verbose=False):
    t0=time.time()
    K=Fld(D,fd); fd=K.fd; R=K.R; kap=K.kappa
    P_,Q_=(1,2) if D%4==1 else (0,1)
    s=len(cf_quadratic(P_,Q_,D)[1])
    res=dict(D=D,s=s,kappa=kap,Neps=fd.Neps)
    if kap<=2: res.update(eq=True,reason='kappa<=2'); return res
    cap=2*s+(2 if s%2 else 0)
    if kap>cap: res.update(eq=False,reason='kappa>cap'); return res
    by={}
    for i,r in enumerate(R):
        if r.norm()!=1: by.setdefault(K.cls[i],[]).append(i)
    if len(by)<kap: res.update(eq=False,reason='class without non-unit rep'); return res
    order=sorted(by,key=lambda c:len(by[c]))
    c1=order[0]
    zero=QF(D,0)
    def deg(i):
        cs=set()
        for c in order:
            if c==K.cls[i]: continue
            for j in by[c]:
                if K.adm(i,j): cs.add(c); break
        return cs
    def det3(i,j,k,bij,bjk,bik):
        x=R[i]*R[j]*R[k]+bij*bjk*bik*2-R[i]*bjk*bjk-R[j]*bik*bik-R[k]*bij*bij
        return x.a==0 and x.b==0
    alive=[i for i in by[c1] if len(deg(i))>=kap-2]
    if not alive: res.update(eq=False,reason='N7',sec=round(time.time()-t0,2)); return res
    # exact: anchor i in c1 (alive), partner j in another class with b != 0
    def isint(x):
        if D%4==1: return (2*x.a).denominator==1 and (2*x.b).denominator==1 and (2*x.a-2*x.b)%2==0
        return x.a.denominator==1 and x.b.denominator==1
    for i in alive:
        for cj in order[1:]:
            for j in by[cj]:
                for b in K.adm(i,j):
                    al,be=R[i],R[j]; d=al*be-b*b
                    # candidates per class: vectors x with B(x,v)=b1, B(x,w)=b2 ; coordinates G^{-1}(b1,b2)
                    X={}
                    okc=True
                    for c in order:
                        if c in (c1,cj): continue
                        L=[]
                        for k in by[c]:
                            B1=[zero]+K.adm(i,k); B2=[zero]
                            for t in K.adm(j,k): B2+=[t,-t]
                            for b1 in B1:
                                for b2 in B2:
                                    if det3(i,j,k,b,b2,b1):
                                        L.append((k,b1,b2))
                        if not L: okc=False; break
                        X[c]=L
                    if not okc: continue
                    cl=[c for c in order if c not in (c1,cj)]
                    def Bf(p,r):  # B(x_p,x_r) = (b1,b2) G^{-1} (b1',b2')^T
                        return (be*p[1]*r[1]-b*(p[1]*r[2]+p[2]*r[1])+al*p[2]*r[2])/d
                    def ext(chosen,idx):
                        if idx==len(cl): return chosen
                        for cand in X[cl[idx]]:
                            # sign of x free: try both signs via b1,b2 -> -b1,-b2 (Bf sign flips; integrality same)
                            if all(isint(Bf(cand,o)) for o in chosen):
                                r=ext(chosen+[cand],idx+1)
                                if r: return r
                        return None
                    r=ext([],0)
                    if r:
                        res.update(eq=True,reason='witness',frame=[str(al),str(be),str(b)],others=[(str(R[k]),str(b1),str(b2)) for k,b1,b2 in r],sec=round(time.time()-t0,2)); return res
    res.update(eq=False,reason='search',sec=round(time.time()-t0,2)); return res
if __name__=='__main__':
    for D in map(int,sys.argv[1:]): print(decide(D),flush=True)
