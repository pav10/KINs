# unimodular frame lattices: solve 1 + t kappa - n0 kappa^2 = +-rho^e (e even), then inspect CF of y
import sys; sys.path.insert(0,'.')
from fractions import Fraction as Fr
from math import isqrt
def cfy(t,n0,maxlen=400):
    D=t*t+4*n0; P,Q=t,2; out=[]; seen={}; r=isqrt(D)
    while (P,Q) not in seen and len(out)<maxlen:
        seen[(P,Q)]=len(out); aa=(P+r)//Q; out.append(aa); P=aa*Q-P; Q=(D-P*P)//Q
    return out
res=[]
for a in range(1,13):
  Fb=[0,1]
  for _ in range(60): Fb.append(a*Fb[-1]+Fb[-2])
  for U in range(a+1,a+8):
    dU=U*U-a*U-1
    for e in range(2,40,2):
      for sg in (1,-1):
        x,z=sg*Fb[e-1],sg*Fb[e]
        # t - n0(2U-a) = z ; t(U-a) - n0((U-a)^2+1) = x-1
        A=[[1,-(2*U-a)],[U-a,-((U-a)**2+1)]]; b=[z,x-1]
        det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
        t=Fr(b[0]*A[1][1]-A[0][1]*b[1],det); n0=Fr(A[0][0]*b[1]-A[1][0]*b[0],det)
        if t.denominator!=1 or n0.denominator!=1 or t<=0 or n0<=0 or n0>t: continue
        t,n0=int(t),int(n0)
        cf=cfy(t,n0)
        if cf[0]!=t: continue
        P=cf[1:]
        if len(P)>=400: continue
        res.append((a,U,e,sg,t,n0,len(P)%2,P[:30],len(P)))
for x in res:
    if x[6]==0: print("EVEN|P| (odd s):",x)
print(len(res),"solutions;", sum(1 for x in res if x[6]==0),"with odd s")
for x in res[:15]: print(x)
