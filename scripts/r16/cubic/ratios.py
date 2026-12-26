"""Prop. 7(iii): ratios B_k/A_k pairwise distinct for |k|<=60, family (a,t,c1,c0)."""
import sys
from fractions import Fraction as Fr
a,t,c1,c0=[int(s) for s in sys.argv[1:5]] if len(sys.argv)>4 else (1,1,2,-1)
F={0:0,1:1}
for m in range(2,130): F[m]=a*F[m-1]+F[m-2]
for m in range(-1,-130,-1): F[m]=F[m+2]-a*F[m+1]
R={}
for k in range(-60,61):
    A=F[2*k-1]+t*F[2*k]; B=F[2*k]**2*(c1*F[2*k-1]-c0*F[2*k])
    assert A>0
    R[k]=Fr(B,A)
print('distinct:',len(set(R.values()))==len(R), ' increasing on k>=0:', all(R[k]<R[k+1] for k in range(0,60)))
