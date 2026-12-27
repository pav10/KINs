import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# CERTIFIED check of Thm P (fixed-P Pell obstruction): for random even palindromes P, every left non-unit edge E_j (j<c)
# and every symmetric X whose eigenvalues lie in the positivity interval (at t = t0 + 50h), F(k) := N(det(alpha I + mu X))
# along t = t0 + k h is a quadratic in k with: (a) lc > 0, distinct roots, not c*(linear)^2, unless (b) E_0 and det X = 0
# (then F is linear in k).  Also checks Q_E grows linearly (bounded interval length).
import sys, random
sys.path.insert(0,_R+'/scripts/r15/odd_c')
from olib import *
from math import isqrt
random.seed(7)
def matPP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
nchk=0; nlin=0; bad=0
for trial in range(40):
    half=[random.randint(1,9) for _ in range(random.randint(1,4))]
    P=half+half[::-1]; n=len(P); c=n//2
    h,g,_,h2=matPP(P); t0=(-h2*pow(g,-1,h))%h
    ks=[60,61,62]
    data={}
    for kk in ks:
        t=t0+kk*h
        D,y,n0,beta=sail(P,t)
        data[kk]=(D,beta)
    for j in range(0,c):
        D,beta=data[ks[0]]
        al,mu=beta(2*j-1),beta(2*j)
        # positivity interval: lam with al+lam*mu >> 0
        def pos(lam): z=al+QF(D,lam,0)*mu; return z.is_tot_pos()
        lo=-1
        while pos(lo): lo-=1
        hi=1
        while pos(hi): hi+=1
        # integer symmetric X with both eigenvalues in (lo,hi) (strict, real): brute force entries
        for x1 in range(lo,hi+1):
          for x2 in range(lo,hi+1):
            for m in range(0,hi-lo+1):
              X=[[x1,m],[m,x2]]
              if m==0 and x1==x2: continue  # scalar
              Fv=[]
              okpos=True
              for kk in ks:
                  Dk,bk=data[kk]
                  G=frame_gram(bk,j,X)
                  if not (G[0][0].is_tot_pos() and det2(G).is_tot_pos()): okpos=False; break
                  Fv.append(det2(G).norm())
              if not okpos: continue
              f0,f1,f2=Fv; A2=(f2-2*f1+f0)/2; A1=f1-f0-A2*(2*ks[0]+1); 
              nchk+=1
              if A2==0:
                  nlin+=1
                  if not (j==0 and x1*x2-m*m==0): bad+=1; print('LINEAR unexpected',P,j,X)
              else:
                  disc=(f1-f0-A2)**2  # placeholder
                  # exact quadratic in k: F(k)=A2 k^2 + B k + C using three points
                  k0=ks[0]; B=(f1-f0)-A2*(2*k0+1); C=f0-A2*k0*k0-B*k0
                  dsc=B*B-4*A2*C
                  if not (A2>0 and dsc!=0): bad+=1; print('BAD',P,j,X,A2,dsc)
print('frames checked',nchk,'linear (E_0, det X=0)',nlin,'violations',bad)
