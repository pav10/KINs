import os as _os
"""Lemma B test: longest flanked constant run r (a=b c^2, flanks > a) in the period of omega vs the bound
1 + ln(6 Delta)/(4 ln phi).  Uses repo cf_period. Fields: R13 records (run_big/run_211) + all D<20000 squarefree."""
import sys,json,math
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r13/runs'); sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'src')
from flist import cf_period
from math import isqrt
phi=(1+5**.5)/2
def runs_flanked(cf):
    # cf = period of omega's CF (partial quotients P_1..P_s with s even?), sail: u_j = odd positions, b_j even (cyclic)
    s=len(cf); seq=cf*4; best=0
    for st in range(s, 2*s):
        # u_1 at seq[st] (treat as odd position), b_1 = seq[st-1], u_0 = seq[st-2]
        a=seq[st]; b=seq[st-1]
        if a%b or isqrt(a//b)**2!=a//b: continue
        if seq[st-2]<=a: continue
        r=0; i=st
        while seq[i]==a and seq[i+1]==b and r<s: r+=1; i+=2
        if r and seq[i]>a: best=max(best,r)
    return best
worst=0
for D in range(2,20000):
    if any(D%(p*p)==0 for p in range(2,isqrt(D)+1)): continue
    cf=cf_period(D); cf=cf[:-1] if False else cf
    Delta=D if D%4==1 else 4*D
    r=runs_flanked(cf)
    bound=1+math.log(6*Delta)/(4*math.log(phi))
    worst=max(worst,r/bound)
    assert r<=bound,(D,r,bound)
print('all squarefree D<20000: max r/bound =',round(worst,3))
for f in [_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'data/r13/run_big.jsonl',_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'data/r13/run_211.jsonl']:
    for l in open(f):
        d=json.loads(l); D=int(d['D']); r=d.get('r')
        Delta=D if D%4==1 else 4*D
        print(f.split('/')[-1],'r=',r,'bound=',round(1+math.log(6*Delta)/(4*math.log(phi)),2))
