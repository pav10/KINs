import sys; sys.path.insert(0,'.')
from cert import cf_quadratic
from math import isqrt
hits=[]
for b in range(1,8):
  for c in range(1,6):
    a=b*c*c
    for n0 in range(1,a+1):
        d=a*a+4*n0
        if isqrt(d)**2==d: continue
        # y=(a+sqrt d)/2 ; represent as (P+sqrt d)/Q with Q=2
        cf=cf_quadratic(a,2,d,400)
        # period
        per=None
        for L in range(1,200):
            if cf[1:1+L]==cf[1+L:1+2*L] and cf[1+L]==cf[0]: per=L;break
        if per is None: continue
        # run symmetric about t: P_1=b, then alternate a,b,..., flank (u-entry) > a
        P=cf[1:1+per]
        k=0; ok=False
        # entries after t: positions 1(b-type),2(u-type),...
        i=1
        while i<len(P):
            if i%2==1:
                if P[i-1]!=b: break
            else:
                if P[i-1]>a: ok=True; break
                if P[i-1]!=a: break
            i+=1
        if ok and per%2==1: hits.append((b,c,a,n0,per,P[:8]))
print(len(hits)); print(hits[:20])
