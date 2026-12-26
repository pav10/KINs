import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""EMPIRICAL exploration: generic-limit planes spanned by two left points x1,x2 with off-diagonal beta=(b0,b1):
Gram G(y) = [[x1, beta],[beta, x2]] (entries in Z+Zy). Count left points represented; record whether some edge gets 2 values."""
import sys, itertools
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
from fractions import Fraction as F
def run(P,B=6,U=12):
    S=sail(P); pts=points(S,0); x0=S['x0']; c=S['c']
    PL=list(pts.keys())
    best_nf=(0,None); best_f=(0,None)
    for i1 in range(len(PL)):
        for i2 in range(i1+1,len(PL)):
            x1=PL[i1]; x2=PL[i2]
            for b0 in range(-B*4,B*4+1):
                for b1 in range(-B,B+1):
                    Q0=(x1[0],b0,x2[0]); Q1=(x1[1],b1,x2[1])
                    if not pos(Q0,Q1,x0): continue
                    hits=set(); per={}
                    for u1 in range(0,U+1):
                        for u2 in range(-U,U+1):
                            if u1==0 and u2<=0: continue
                            p=Q0[0]*u1*u1+2*Q0[1]*u1*u2+Q0[2]*u2*u2
                            q=Q1[0]*u1*u1+2*Q1[1]*u1*u2+Q1[2]*u2*u2
                            if (p,q) in pts:
                                hits.add((p,q)); lab=pts[(p,q)]; per[lab[1]]=per.get(lab[1],0)+1
                    frame=any(v>=2 for v in per.values())
                    n=len(hits)
                    if frame and n>best_f[0]: best_f=(n,(x1,x2,b0,b1))
                    if not frame and n>best_nf[0]: best_nf=(n,(x1,x2,b0,b1),sorted(per))
    return c,best_f,best_nf
for Ps in sys.argv[1:]:
    print(Ps, run(eval(Ps)))
