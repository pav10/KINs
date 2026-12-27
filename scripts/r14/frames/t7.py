from diag import *
from sympy import factorint, sqrt
r=6; P=[2]+[1]*(2*r+1)+[2]; h,g,h2,t0=tvals(P); t=t0
D,y,n0=yfield(P,t); d=run_data(P,t)
res=values(D,d['G']); lab,reps=label(res)
print(D, lab)
for E,vals in enumerate(res): print(E,[(v.norm(), factorint(int(v.norm()))) for v in vals])
