import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# scan odd-period fields: exact S_uni (max over all unimodular lattices = quaternion pairs, Thm 20.1)
# outcome use: S_uni > 3(s+1)/2 means S = S_uni exactly (Thm 19.1(a)); records guide constructions.
import sys,time,json
sys.path.insert(0,_R+'/scripts/r12/s34'); sys.path.insert(0,_R+'/src')
from unimod import *
from indec import cf_list
from math import isqrt
def sqf(n):
    p=2
    while p*p<=n:
        if n%(p*p)==0: return False
        p+=1 if p==2 else 2
    return True
def okprimes(n):
    m=n; p=3
    if m%2==0: m//=2
    while p*p<=m:
        if m%p==0:
            if p%4==3: return False
            m//=p
        p+=2
    return m%4!=3
lo,hi,k,w,out=map(str,sys.argv[1:6]); lo,hi,k,w=int(lo),int(hi),int(k),int(w)
f=open(out,'a')
for D in range(lo+k,hi,w):
    if D%4 not in (1,2) or not sqf(D) or not okprimes(D) or isqrt(D)**2==D: continue
    cf,dl,s=cf_list(D,2)
    if s%2==0 or s>21: continue
    fld=field(D)
    if fld['Ne']!=-1: continue
    E=fld['edges']
    bnd=s+1+0.5*(sum(min(e['u']-1,2) for e in E if e['Q']>1)+sum(min(e['u']-1,4) for e in E if e['Q']==1))
    if bnd < s+1: continue
    t=time.time(); r=run(D)
    if r['Suni']>=s:
        r.pop('pats'); r['bnd']=bnd; r['sec']=round(time.time()-t,1)
        f.write(json.dumps(r)+'\n'); f.flush()
