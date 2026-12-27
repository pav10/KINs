import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,(_R + '/scripts/r16/odd'))
from pellsolve import Fcoef
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
a,b,c,r=map(int,sys.argv[1:5])
for V in range(int(sys.argv[5]),int(sys.argv[6])):
    if V<=a: continue
    L=[b]+[a,b]*r; P=L[::-1]+[V]+[V]+L
    h,t0,al,be,ga=Fcoef(P,a,c); N0=be*be-4*al*ga
    n=int(pari(f'#bnfisintnorm(bnfinit(x^2-{4*al},1),{N0})'))
    print(V,'nsol',n,'t0 parity',t0%2,'h parity',h%2,flush=True)
