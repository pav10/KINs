import random, sympy
from math import isqrt, gcd, sqrt
random.seed(1)
worst=0; tests=0
for _ in range(3000):
    a1=random.randint(1,60); b1=random.randint(-200,200)
    if gcd(a1,b1)!=1: continue
    a2=random.randint(1,60); b2=random.randint(-200,200)
    R=a1*b2-a2*b1
    if R==0: continue
    X=random.choice([100,1000,5000])
    cnt=sum(1 for k in range(1,X+1) if (lambda v: v>0 and isqrt(v)**2==v)((a1*k+b1)*(a2*k+b2)))
    bound=2*sympy.divisor_count(abs(R))*2**(len(sympy.primefactors(a1))+1)*(sqrt(X)+sqrt(abs(b1))+1)
    tests+=1; worst=max(worst,cnt/bound)
print("tests",tests,"max count/bound",worst)
