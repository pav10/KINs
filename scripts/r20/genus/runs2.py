import sys, math
sys.argv=[0,'0','6']; exec(open('runs.py').read().split('Dmax=')[0])
import collections
mx=collections.defaultdict(lambda:(0,0,None))
for D in range(5,200000):
    if D%4==1 or not sqf(D): continue
    a=cf(D); n=len(a); top=0; tw=None
    for l in range(1,7):
        for i in range(n-2*l+1):
            j=i+l
            while j<n and a[j]==a[j-l]: j+=1
            if j-i>=2*l and j-i>top: top=j-i; tw=(l,tuple(a[i:i+l]))
    b=int(math.log2(D))
    if top>mx[b][0]: mx[b]=(top,D,tw)
for b in sorted(mx):
  t,D,tw=mx[b]
  if D: print(b,D,t,tw,round(t/math.log(D),3))
