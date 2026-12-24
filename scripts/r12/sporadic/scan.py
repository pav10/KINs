import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# scan squarefree D in [lo,hi), D = r mod m : prefilter (#squarefree parts of sail norms <= cap necessary for kappa<=cap), then gramtest.decide
import sys, json, signal, time, collections
from math import isqrt
from gramtest import decide
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from complete import FieldData
class TO(Exception): pass
def h(*a): raise TO
signal.signal(signal.SIGALRM,h)
lo,hi,r,m,out=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]
M=2*isqrt(hi)+10
sfp=list(range(M+1))
for p in range(2,isqrt(M)+1):
    for k in range(p*p,M+1,p*p):
        while sfp[k]%(p*p)==0: sfp[k]//=p*p
def sqfree(D):
    p=2
    while p*p<=D:
        if D%(p*p)==0: return False
        p+=1
    return True
def pre(D):
    """(s, #distinct squarefree parts of |norms| of all convergents in one period)  -- lower bound for kappa via tp ones only"""
    if D%4==1: P,Q=1,2
    else: P,Q=0,1
    Q0=Q; rt=isqrt(D)
    a=(P+rt)//Q; P=a*Q-P; Q=(D-P*P)//Q
    start=(P,Q); k=1; parts=set(); s=0
    while True:
        a=(P+rt)//Q; P=a*Q-P; Q=(D-P*P)//Q; k+=1; s+=1
        if k%2==0: parts.add(sfp[Q//Q0])
        if (P,Q)==start: break
    return s,len(parts)
cnt=collections.Counter(); t0=time.time()
f=open(out,'a')
for D in range(lo,hi):
    if D%m!=r or D%4==0 or not sqfree(D): continue
    s,npart=pre(D)
    cap=2*s+(2 if s%2 else 0)
    # for s odd the period of tp convergents is 2s: parts computed over one s-period of alternating signs; safe: only skip if npart > cap
    if npart>cap: cnt['pre']+=1; continue
    try:
        signal.alarm(150); g=decide(D); signal.alarm(0)
    except TO:
        cnt['timeout']+=1; f.write(json.dumps(dict(D=D,s=s,timeout=True))+'\n'); f.flush(); continue
    key=g['reason']+('' if g['kappa']<=2 or g['reason'] in('kappa>cap',) else '/N%+d'%g['Neps'])
    cnt[key]+=1
    if g['reason'] in ('search','witness','N7','kappa<=2'):
        f.write(json.dumps({k:g[k] for k in g if k in ('D','s','kappa','Neps','eq','reason','sec','frame','others')})+'\n'); f.flush()
f.write(json.dumps(dict(summary=dict(cnt),lo=lo,hi=hi,r=r,m=m,sec=round(time.time()-t0)))+'\n'); f.close()
