import sympy as sp, math
from fractions import Fraction as Fr
lam=(1+5**.5)/2; lamp=-1/lam
def fib(m):
    a,b=0,1
    for _ in range(m): a,b=b,a+b
    return a
def Pr(r,u,v):
    # solve F(r,1)=0, F'(r,1)=0 for q2,q1 (Fractions); F=n P + y Q, n=v*(q1 v+q2(v-u)-u)
    r=Fr(r)
    P=(r*r-r-1)*(r-1); dP=(2*r-1)*(r-1)+(r*r-r-1)
    # F(r)= v*(q1 v+q2(v-u)-u)*P + q2 r^2+q1 r+(1-q2-q1)
    # coefficients in q2,q1, const
    A=[v*(v-u)*P + r*r-1, v*v*P + r-1, -u*v*P+1]
    B=[v*(v-u)*dP + 2*r, v*v*dP + 1, -u*v*dP]
    det=A[0]*B[1]-A[1]*B[0]
    if det==0: return None
    q2=(-A[2]*B[1]+A[1]*B[2])/det; q1=(-A[0]*B[2]+A[2]*B[0])/det
    return q2,q1
