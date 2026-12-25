# Even case: does a non-unimodular frame lattice (N det = J^2, J>1) have a classical unimodular overlattice?
# Outcome: yes -> 2s values beyond J=1 (CRT-able?); no -> supports R14 7.
import sys, itertools; sys.path.insert(0,'.')
from olib import *
from fractions import Fraction as Fr
def test(P,t,X,j0=1):
    D,y,n0,beta=sail(P,t)
    G=frame_gram(beta,j0,X); d=det2(G)
    J2=d.norm()
    # O basis 1, w
    w = QF(D,Fr(1,2),Fr(1,2)) if D%4==1 else QF(D,0,1)
    one=QF(D,1,0); z=QF(D,0,0)
    Ginv=[[G[1][1]/d, (z-G[0][1])/d],[(z-G[1][0])/d, G[0][0]/d]]
    Obasis=[one,w]
    def isint(x):
        # x in O ?
        if D%4==1:
            # x = A + B sqrt D = (A - B) + 2B w
            A,B=x.a,x.b; return (2*B).denominator==1 and (A-B).denominator==1
        return x.a.denominator==1 and x.b.denominator==1
    # enumerate v in O^2 mod G O^2 : brute force small coefficient box
    J=int(round(float(J2)**0.5))
    hits=[]
    R=range(0,J)  # coefficients 0..J-1 of 1,w in each coord (O^2/J O^2 covers O^2/G O^2 since J kills? det G | J^2...)
    for c in itertools.product(R,repeat=4):
        if c==(0,0,0,0): continue
        v=[QF(D,c[0],0)+QF(D,c[1],0)*w, QF(D,c[2],0)+QF(D,c[3],0)*w]
        x=[Ginv[0][0]*v[0]+Ginv[0][1]*v[1], Ginv[1][0]*v[0]+Ginv[1][1]*v[1]]
        if isint(x[0]) and isint(x[1]): continue
        q=G[0][0]*x[0]*x[0]+G[0][1]*x[0]*x[1]*2+G[1][1]*x[1]*x[1]
        if isint(q): hits.append(c)
    return D,J2,len(hits)
for (U,a,i,m) in [(10,9,1,3),(11,9,1,3),(9,8,3,4)]:
  for r in (1,):
    P=[U]+[a]*(2*r+1)+[U]
    h,g,h2,t0=tvals_any(P)
    for k in range(0,4):
        t=t0+k*h
        Jv=Fr((U*U-a*U-1)*t+2*U-a,h)
        if Jv>7: break
        print((U,a,r,k),"J",Jv, test(P,t,[[i,m],[m,a-i]]))
print("---- a=1 family")
for r in (1,2,4):
    U,a=2,1
    P=[U]+[a]*(2*r+1)+[U]
    h,g,h2,t0=tvals_any(P)
    for k in range(0,6):
        t=t0+k*h
        Jv=Fr((U*U-a*U-1)*t+2*U-a,h)
        print((U,a,r,k),"J",Jv, test(P,t,[[0,1],[1,1]]))
print("---- a=4 interior")
for r in (1,2):
    U,a=5,4
    P=[U]+[a]*(2*r+1)+[U]
    h,g,h2,t0=tvals_any(P)
    for k in range(0,3):
        t=t0+k*h
        Jv=Fr((U*U-a*U-1)*t+2*U-a,h)
        print((U,a,r,k),"J",Jv, test(P,t,[[1,2],[2,3]]))
