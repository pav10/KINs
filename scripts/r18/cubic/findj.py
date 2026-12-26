import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# find small s with D squarefree quickly: check small primes first, then factor (timeout via alarm)
import sys, signal
from family import data
sys.path.insert(0,(_R + '/scripts/r17/referee/cubic'))
import cypari2; pari=cypari2.Pari(); pari.allocatemem(10**9)
m=int(sys.argv[1]); smax=int(sys.argv[2])
d=data(m); v,u,W=d['v'],d['u'],d['W']
from sympy import primerange
small=list(primerange(2,2000))
for s in range(smax):
    j=(v+1)//2+v*s; l=u*u*W*W*j-4; qv=(d['a']*j*j+d['b']*j+d['c'])//(v*v)
    N=j*l*qv
    if any(N%(p*p)==0 for p in small): continue
    ok=True
    for x in (j,l,qv):
        if pari.issquarefree(x)==0: ok=False; break
    print('s',s,'squarefree' if ok else 'not sf', 'digits', len(str(qv)), flush=True)
    if ok: break
