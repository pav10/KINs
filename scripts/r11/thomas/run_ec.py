import sys, scan_ec, time
from th import pari
def good(a):
    f=pari(f"x^3-{3*a+3}*x^2+{a*(2*a+3)}*x-1"); return pari.poldisc(f)==pari.nfdisc(f)
lo,hi=int(sys.argv[1]),int(sys.argv[2])
for a in range(lo,hi+1):
    if good(a):
        t0=time.time(); scan_ec.run(a,verbose=2); print('  time',round(time.time()-t0,1),flush=True)
