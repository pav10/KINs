from common import *
from kappa_test import kappa_test
import signal, json, time
class TO(Exception): pass
def h(*a): raise TO
signal.signal(signal.SIGALRM,h)
for x in sys.argv[1:]:
    A,q,n=map(int,x.split(','))
    B,c0,disc,D,ok=field(A,q,n)
    if not ok: print(x,'not fundamental'); continue
    t=time.time(); rec=dict(A=A,q=q,n=n,B=B,D=D,even=(disc!=D))
    try:
        signal.alarm(900); r=kappa_test(D); rec.update({k:r[k] for k in r if k in('s','kappa','eq','reason','best_restricted','frame','gens')})
    except TO: rec['timeout']=True
    signal.alarm(0); rec['sec']=round(time.time()-t)
    print(json.dumps(rec),flush=True)
