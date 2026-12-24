import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# kappa in {3,4} only: prefilter (<=4 squarefree parts of tp sail norms, early exit), FieldData, gramtest.decide
import sys, json, signal, time, collections
from math import isqrt
import gramtest
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from complete import FieldData
class TO(Exception): pass
def h(*a): raise TO
signal.signal(signal.SIGALRM,h)
lo,hi,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
M=2*isqrt(hi)+10
sfp=list(range(M+1))
for p in range(2,isqrt(M)+1):
    for k in range(p*p,M+1,p*p):
        while sfp[k]%(p*p)==0: sfp[k]//=p*p
def pre(D):
    if D%4==1: P,Q=1,2
    else: P,Q=0,1
    Q0=Q; rt=isqrt(D)
    a=(P+rt)//Q; P=a*Q-P; Q=(D-P*P)//Q
    start=(P,Q); k=1; parts=set(); s=0
    while True:
        a=(P+rt)//Q; P=a*Q-P; Q=(D-P*P)//Q; k+=1; s+=1
        if k%2==0:
            parts.add(sfp[Q//Q0])
            if len(parts)>4: return None
        if (P,Q)==start: break
    return s
cnt=collections.Counter(); t0=time.time(); f=open(out,'a')
CH=20000
for a in range(lo,hi,CH):
    b=min(hi,a+CH); sq=bytearray([1])*(b-a)
    p=2
    while p*p<b:
        st=((a+p*p-1)//(p*p))*p*p
        for x in range(st,b,p*p): sq[x-a]=0
        p+=1
    for D in range(a,b):
        if not sq[D-a]: continue
        s=pre(D)
        if s is None: continue
        cnt['prepass']+=1
        try:
            signal.alarm(120); fd=FieldData(D); kap=len(fd.class_reps)
            if kap<3 or kap>4: signal.alarm(0); cnt['kappa%s'%('<3' if kap<3 else '>4')]+=1; continue
            g=gramtest.decide(D,fd); signal.alarm(0)
        except TO:
            cnt['timeout']+=1; f.write(json.dumps(dict(D=D,s=s,timeout=True))+'\n'); f.flush(); continue
        cnt[g['reason']+'/k%d/N%+d'%(g['kappa'],g['Neps'])]+=1
        if g['eq'] or g['reason'] in('search','N7'):
            f.write(json.dumps({k:g[k] for k in g if k in ('D','s','kappa','Neps','eq','reason','sec')})+'\n'); f.flush()
    f.write(json.dumps(dict(done_to=b,cnt=dict(cnt),sec=round(time.time()-t0)))+'\n'); f.flush()
