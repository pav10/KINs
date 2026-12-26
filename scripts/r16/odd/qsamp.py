import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# sample unimodular lattices (quaternion pairs A,B) directly; D = |A|^2|B|^2; record s□ for odd s.
# outcome: s□ = 2s+2 at some s >= 5 would CERTIFY attainment of the odd bound beyond s = 3 (R12).
import sys, json, random, time
sys.path.insert(0,_R+'/scripts/r12/s34'); sys.path.insert(0,_R+'/src')
from unimod import *
from indec import cf_list
from math import isqrt, gcd
from sympy import factorint
seed,secs,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
random.seed(seed); f=open(out,'a'); T=time.time(); best={}
def rnd_pure(maxc):
    while True:
        v=tuple(random.randint(-maxc,maxc) for _ in range(3))
        if any(v) and gcd(*[abs(x) for x in v])==1: return v
while time.time()-T<secs:
    A=rnd_pure(random.choice([2,3,4,6,9])); A=(0,abs(A[1]),abs(A[2])) if random.random()<0.6 else A
    B=rnd_pure(random.choice([20,40,80,150]))
    dA=sum(x*x for x in A); dB=sum(x*x for x in B); D=dA*dB
    if D%4!=1 or any((A[l]-B[l])%2 for l in range(3)): continue
    if D<1000 or isqrt(D)**2==D: continue
    if any(e>1 for e in factorint(D).values()): continue
    cf,dl,s=cf_list(D,2)
    if s%2==0 or s<5 or s>25: continue
    try:
        fld,i0,lam=setup(D)
    except AssertionError: continue
    X,ev=lattice(D,fld,i0,lam,A,B)
    allv=[v for _,vs in ev for v in vs]; c=classes(allv)
    if c>=best.get(s,0) and c>=s:
        best[s]=c
        f.write(json.dumps(dict(D=D,s=s,A=A,B=B,c=c,k=[k for k,_ in ev],nv=[len(v) for _,v in ev],u=[e['u'] for e in fld['edges']]))+'\n'); f.flush()
