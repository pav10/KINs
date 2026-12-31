import sys; sys.argv=['x']
from base import data
from math import isqrt
bad=[];rd=[]
for r in range(0,61):
    A=data(16,1,4,r,(17,17))['A']; F=isqrt(4*A+5); w=isqrt(5*F*F-9)
    ok=[s for s in (w,-w) if (s+4)%50==0 and (s-4)%2==0 and 5*((s+4)//50)*((s-4)//2)==A]
    if not ok: bad.append(r)
    if r%5==1 and A%205: rd.append(r)
print('r<=60 without A=5 d1 d2 factorisation:',bad,' r≡1(5) with 205∤A:',rd)
