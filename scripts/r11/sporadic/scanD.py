# scan squarefree D in [lo,hi): prefilter (<=4 squarefree parts among sail-vertex norms), then kappa, then kappa_test
from common import *
from kappa_test import kappa_test
import signal, json
class TO(Exception): pass
def h(*a): raise TO
signal.signal(signal.SIGALRM,h)
lo,hi,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
M=2*isqrt(hi)+10
sfp=list(range(M+1))
for p in range(2,isqrt(M)+1):
    for m in range(p*p,M+1,p*p):
        while sfp[m]%(p*p)==0: sfp[m]//=p*p
def sqfree(D):
    p=2
    while p*p<=D:
        if D%(p*p)==0: return False
        p+=1
    return True
def pre(D):
    if D%4==1: P,Q=1,2
    else: P,Q=0,1
    Q0=Q; r=isqrt(D)
    a=(P+r)//Q; P=a*Q-P; Q=(D-P*P)//Q
    start=(P,Q); k=1; parts=set(); s=0
    while True:
        a=(P+r)//Q; P=a*Q-P; Q=(D-P*P)//Q; k+=1; s+=1
        if k%2==0:
            parts.add(sfp[Q//Q0])
            if len(parts)>4: return None
        if (P,Q)==start: break
    return s
for D in range(lo,hi):
    if D%4==0 or not sqfree(D): continue
    s=pre(D)
    if s is None: continue
    try:
        signal.alarm(100)
        fd=FieldData(D); kap=len(fd.class_reps)
        if kap<3 or kap>4: signal.alarm(0); continue
        r=kappa_test(D,fd)
        rec=dict(D=D,s=s,kappa=kap,Neps=fd.Neps,eq=r['eq'],reason=r['reason'])
    except TO:
        rec=dict(D=D,s=s,timeout=True)
    signal.alarm(0)
    if rec.get('eq') or rec.get('timeout') or rec.get('reason')=='search':
        open(out,'a').write(json.dumps(rec)+'\n')
print('done',lo,hi)
