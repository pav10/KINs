import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import json,time,collections,signal,sys
from gramtest import decide
class TO(Exception): pass
def h(*a): raise TO
signal.signal(signal.SIGALRM,h)
t=time.time(); bad=0; c=collections.Counter(); n=0
out=open('val5000.log','w')
for l in open(_os.path.join(_ROOT, "data/r9/kappa_5000.jsonl")):
    r=json.loads(l); n+=1; t1=time.time()
    try:
        signal.alarm(int(sys.argv[1])); g=decide(r['D']); signal.alarm(0)
    except TO:
        c['timeout']+=1; out.write("TIMEOUT %d kappa %d\n"%(r['D'],r['kappa'])); out.flush(); continue
    c[g['reason']]+=1
    if time.time()-t1>3: out.write("slow %d kappa %d %s %.1f\n"%(r['D'],r['kappa'],g['reason'],time.time()-t1)); out.flush()
    if g['eq']!=r['eq'] or g['kappa']!=r['kappa']: bad+=1; out.write("DIFF %d %s %s\n"%(r['D'],r.get('reason'),g)); out.flush()
out.write("fields %d mismatches %d %s sec %d\n"%(n,bad,dict(c),round(time.time()-t))); out.close()
