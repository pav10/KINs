"""Search: two-step blocks (u1,b),(u2,b) whose sail transfer C = C(u1,b) C(u2,b) is the regular representation of
w^2, w = p + q rho in Z[rho], rho^2 = tau rho + nu (then W = pI + qX propagates a frame Gram alpha I + mu X across
the block; X integral symmetric with char poly x^2 - tau x - nu).  Outcome: existence of non-constant blocks decides
whether 'frame propagation' needs constant runs (lemma test for Prop. C in proofs.txt)."""
from math import isqrt
def C(u,b): return [[1,b],[u,1+u*b]]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
found=[]
for b in range(1,8):
  for u1 in range(1,25):
    for u2 in range(1,25):
      if u1==u2: continue
      M=mm(C(u1,b),C(u2,b)); c11,c12,c21,c22=M[0][0],M[0][1],M[1][0],M[1][1]
      if c21%c12 or (c22-c11)%c12: continue
      nu=c21//c12; tau=(c22-c11)//c12
      # w^2 = c11 + c12 rho : p^2+nu q^2 = c11, 2pq + tau q^2 = c12
      sols=[(p,q) for q in range(-60,61) for p in range(-200,201) if p*p+nu*q*q==c11 and 2*p*q+tau*q*q==c12]
      if not sols: continue
      # X = [[x,m],[m,tau-x]], det = -nu: x(tau-x) - m^2 = -nu
      Xs=[(x,m) for x in range(0,min(u1,u2)+1) for m in range(0,60) if x*(tau-x)-m*m==-nu]
      found.append((b,u1,u2,tau,nu,sols[:2],Xs))
for f in found: print(f)
