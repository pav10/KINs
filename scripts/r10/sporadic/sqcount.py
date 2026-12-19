from sympy import factorint, symbols, factor_list, resultant
from math import gcd
q=symbols('q')
F1=[q**3-q**2-1,q**3-q**2+1,q**3+q**2-1,q**3+q**2+1]
F2=[q**4-q-1,q**4-q+1,q**4+q-1,q**4+q+1]
for F in (F1,F2):
    print([factor_list(f)[1].__len__() for f in F], 'resultants', [resultant(F[i],F[j]) for i in range(4) for j in range(i+1,4)])
def sqf_fam(fs,x):
    vals=[int(f.subs(q,x)) for f in fs]
    if any(gcd(vals[i],vals[j])>1 for i in range(4) for j in range(i+1,4)): return False
    return all(all(e==1 for e in factorint(v).values()) for v in vals)
import sys
N1,N2=int(sys.argv[1]),int(sys.argv[2])
c1=sum(sqf_fam(F1,x) for x in range(2,N1+1)); print('Family I squarefree q in [2,%d]:'%N1,c1)
c2=sum(sqf_fam(F2,x) for x in range(2,N2+1)); print('Family II squarefree q in [2,%d]:'%N2,c2)
# local densities for small p: rho(p^2)
from sympy import primerange
for p in primerange(2,30):
    r1=sum(1 for x in range(p*p) if (x**3-x**2-1)*(x**3-x**2+1)*(x**3+x**2-1)*(x**3+x**2+1)%(p*p)==0)
    print(p,r1,end='; ')
