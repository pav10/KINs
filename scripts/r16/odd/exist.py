import sys
sys.set_int_max_str_digits(0)
from pellsolve import Fcoef, pari
from math import isqrt
for (a,b,c) in [(4,4,1),(8,2,2),(9,9,1),(6,6,1)]:
  for V in range(a+1,a+9):
    L=[b]+[a,b]; P=L[::-1]+[V,V]+L
    h,t0,al,be,ga=Fcoef(P,a,c); N0=be*be-4*al*ga; Dl=4*al
    ns=pari(f'#bnfisintnorm(bnfinit(x^2-{Dl},1),{N0})')
    # local check: F(k) mod 8 and mod small p squares possible with t odd?
    loc=[]
    for m in (8,9,5,7,16,3):
        ok=any(((al*k*k+be*k+ga)%m) in {(j*j)%m for j in range(m)} and (t0+k*h)%2==1 for k in range(2*m))
        loc.append(ok)
    print((a,b,c),V,'#norm-sols',ns,'local(t odd) mod 8,9,5,7,16,3:',loc)
