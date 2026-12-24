"""Theorem A test: predicted validity of (c,sg,A,B) on each Q_E=2 edge vs exact integrality (xmodel.build_lattice)."""
import sys, json
R=__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..")+"/"
sys.path[:0]=[R+'scripts/r10/noncl',R+'scripts/r9/noncl',R+'src']
from qbuild import *
from xmodel import build_lattice
from lattice import Bform
from rqf import QF
def integral(D,X,dl):
    try: G,basis=build_lattice(D,A,X,dl)
    except Exception as e: return None
    two=QF(D,2)
    for x in basis:
        if not Bform(G,x,x).is_integral(): return False
        for y in basis:
            if not (Bform(G,x,y)*two).is_integral(): return False
    return True
def predict(D,key,dl):
    h,n,m,A0,B0,sg=key
    if h!=1: return False
    if D%4==2:
        odd=A0 if n%2 else B0
        return all(x%2 for x in odd)
    if D%8==3: return True
    if D%8==1:
        if not all(x%2 for x in A0+B0): return False
        mu=(dl*QF(D,0,1)).conj()   # = (m+n sqrtD)/2 up to sign
        mm=int(2*mu.a); nn=int(2*mu.b)
        s=sg
        for x in A0+B0: s*=x
        return (s+mm*nn)%4==0
    return False
for D in map(int,sys.argv[1:]):
    dls=edge_deltas(D); Qs=edge_info(D); ks=[k for k in range(len(dls)) if Qs[k]==2]
    if not ks: print(D,'no Q=2 edge'); continue
    tot=ok=val=0; bad=[]
    for key,X in gen(D):
        for k in ks:
            r=integral(D,X,dls[k]); p=predict(D,key,dls[k]); tot+=1
            if r==p: ok+=1
            else: bad.append((key,k,r,p))
            val+=bool(r)
    print(D,'Q2 edges',ks,'cases',tot,'agree',ok,'valid',val,'BAD' if bad else '',bad[:3],flush=True)
