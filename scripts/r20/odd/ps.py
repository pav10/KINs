import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys,time
sys.path.insert(0,(_R + '/scripts/r16/odd'))
sys.set_int_max_str_digits(0)
from pellsolve import solve
a,b,c,r=map(int,sys.argv[1:5]); Vs=range(int(sys.argv[5]),int(sys.argv[6]))
for V in Vs:
    if V<=a: continue
    L=[b]+[a,b]*r; P=L[::-1]+[V]+[V]+L
    t0=time.time()
    try: sols=solve(P,a,c,maxsol=3,iters=6)
    except Exception as e: print(V,'err',e); continue
    print(V,[(len(str(t)),t if t<10**30 else None) for k,t,j in sols],round(time.time()-t0,1),flush=True)
