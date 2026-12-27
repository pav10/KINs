from sympy import factorint
from math import isqrt
def sq(n): return n>0 and isqrt(n)**2==n
def sqf_part(n):
    f=factorint(n); r=1
    for p,e in f.items():
        if e%2: r*=p
    return r
q=14; T=[1,4,9]; U=T+[q-t for t in T]
for k in (2,4,8,12):
    c=k*q+1; a=k+q*(k*k+k*q+1)//2; D=a*a+c
    X={t:1+2*a*t-c*t*t for t in U}
    parts={t:sqf_part(X[t]) for t in U}
    dpart=sqf_part(D)
    ok = len(set(parts.values()))==len(U) and all(p!=1 and p!=dpart for p in parts.values())
    print(k,D,parts,"Lemma5 hyp:",ok)
