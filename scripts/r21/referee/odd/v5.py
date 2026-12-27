from sympy import factorint
from math import isqrt
D=12695319742745
print(factorint(D), D%4)
# CF of omega=(1+sqrt D)/2 : (P + sqrt D)/Q with P=1,Q=2
P,Q=1,2; s=isqrt(D); seen={}; cf=[]
for i in range(50):
    a=(P+s)//Q; cf.append(a)
    if (P,Q) in seen: break
    seen[(P,Q)]=i
    P=a*Q-P; Q=(D-P*P)//Q
print(cf[:12])
