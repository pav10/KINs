from family import data, Dval
from math import gcd
from sympy import primerange
for m in (11,17,23,29,35,41,47):
    d=data(m); v=d['v']
    g=gcd(gcd(d['a'],d['b']),d['c'])
    print('m',m,'gcd(a,b,c)=',g,'gcd(a,v)=',gcd(d['a'],v), 'gcd(kap,u)',gcd(d['kap'],d['u']))
    bad=[]
    for p in primerange(2,60):
        # j ranges over j0 + v s ; s mod p^2
        vals=[Dval(d,(v+1)//2+v*s) for s in range(p*p)]
        fr0=sum(1 for x in vals if x%p!=0)/len(vals)
        fr1=sum(1 for x in vals if x%(p*p)!=0)/len(vals)
        if fr0<1-4.0/p or fr1<1: bad.append((p,round(fr0,3),round(fr1,3)))
    print('   p with frac(p∤D) or frac(p^2∤D) notable:',bad)
