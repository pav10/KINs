import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# cross-check: number of beta_{j,t} eta-orbits (d1.py convention) = #indecomposables mod O^{x,+} from src/indec.py
import sys; sys.path.insert(0,(_R + '/src'))
from indec import indecomposables
from math import isqrt
def sqf(n): return all(n%(d*d) for d in range(2,isqrt(n)+1))
bad=0;n=0
for D in range(5,400,4):
    if not sqf(D): continue
    r=isqrt(D);P,Q=-1,2;a=[];seen={};k=0
    while True:
        a.append((P+r)//Q)
        if k>=1:
            if (P,Q) in seen: s=k-1;break
            seen[(P,Q)]=k
        Pn=a[-1]*Q-P;Q=(D-Pn*Pn)//Q;P=Pn;k+=1
    per=a[1:1+s]; se=s if s%2==0 else 2*s
    cnt=sum((per*2)[j] for j in range(0,se,2))   # sum a_{j+1}, j even mod s_eta
    m=len(indecomposables(D)); n+=1
    if m!=cnt: bad+=1;print(D,m,cnt)
print('fields',n,'mismatch',bad)
