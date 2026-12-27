import sys; sys.path.insert(0,'.')
from kq import *
from fractions import Fraction as Fr
from math import gcd
# (A) Z = c1 n0 + 1 - gJ = 0 as constant, J(t0) == U^{-(2r+2)} mod c1 ; (C) h parity, gcd(c1,h)
bad=0; cnt=0
for a in range(1,16):
  for U in range(a+1,a+9):
    c1=U*U-a*U-1
    for r in range(0,11):
      t0,h,g,h2=t0_of(U,a,r)
      Zc=Fr(c1*h2+h-g*(2*U-a),h)   # Z with n0=(tg+h2)/h, J=(c1 t+2U-a)/h
      J0=Fr(c1*t0+2*U-a,h)
      cnt+=1
      if Zc!=0 or J0.denominator!=1 or (int(J0)*pow(U,2*r+2,c1)-1)%c1!=0: bad+=1; print("bad",a,U,r,Zc,J0)
print("A: cases",cnt,"bad",bad)
for r in range(0,400):
  U=10 if r%3 else 11
  t0,h,g,h2=t0_of(U,9,r); c1=U*U-9*U-1
  assert h%2==1 and gcd(h,c1)==1, r
print("C: h odd, gcd(c1,h)=1 for r<400")
# (B) roots in t of N_j (j=0..r+1), L1, L2; all distinct and != t* ; plus slope nonzero
def linroot(f0,f1): return Fr(-f0)/Fr(f1) if f1!=0 else None
for U0 in (10,11):
 for r in range(0,41):
  U=U0; a=9; i=1
  P=runP(U,a,r); (h,g),(_,h2)=matP(P)
  beta={-1:(1,0),0:(0,1)}
  for k,x in enumerate(P,1): beta[k]=(x*beta[k-1][0]+beta[k-2][0], x*beta[k-1][1]+beta[k-2][1])
  al=lambda j: beta[2*j-1]; mu=lambda j: beta[2*j]
  def Aj(j):
      if j==0: return (al(0)[0]+(U-a)*mu(0)[0], al(0)[1]+(U-a)*mu(0)[1])
      return al(j)
  roots=[]
  for j in range(r+2):
      c,d=Aj(j)[0]+i*mu(j)[0], Aj(j)[1]+i*mu(j)[1]
      # N = c^2 + c d t - d^2 (t g + h2)/h  -> coefficients in t
      f1=Fr(c*d)-Fr(d*d*g,h); f0=Fr(c*c)-Fr(d*d*h2,h)
      assert f1!=0; roots.append(linroot(f0,f1))
  roots += [Fr(-(2*g-2),h), Fr(-(2*g+2),h)]
  c1=U*U-a*U-1; ts=Fr(-(2*U-a),c1)
  assert len(set(roots))==len(roots), (U,r)
  assert ts not in roots, (U,r)
print("B: R15.4 nondegeneracy OK for a=9,X=[[1,3],[3,8]],U in{10,11}, r<=40 (all U both)")
