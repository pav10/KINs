import itertools, math
from fractions import Fraction as F
from fam import *
R_=range(-12,13)
for A in [(3,1,1),(3,3,1),(5,1,1),(5,3,1),(5,3,3),(7,1,1),(5,5,1),(7,3,1),(7,3,3)]:
    a=n2(A); found=0
    for P in itertools.product(range(0,16),repeat=3):
        if P<=(0,0,0) or math.gcd(*P)!=1: continue
        w2=F(n2(P),a)
        if w2.denominator!=1 or math.isqrt(w2.numerator)**2!=w2.numerator: continue
        k=a*math.isqrt(w2.numerator)
        for R in itertools.product(R_,repeat=3):
            if (a*dot(P,R))%k: continue
            r=a*dot(P,R)//k
            if a*n2(R)!=r*r+8: continue
            if not (0<=dot(P,R)<n2(P)): continue
            forms={(dot(A,act(g,P)),dot(A,act(g,R))) for g in TT}
            if len(forms)<12: continue
            print('A',A,'P',P,'R',R,'u = %d t + %d'%(k,r),'|B|^2 = %dt^2+%dt+%d'%(n2(P),2*dot(P,R),n2(R))); found+=1
            if found>=3: break
        if found>=3: break
