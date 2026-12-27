import sys; sys.path.insert(0,'.')
from olib import *
from math import isqrt
from fractions import Fraction as Fr
# c>1 runs: P=(U,b,(a,b)^r,U); G_S = alpha_1 I + c mu_1 S, S sym, tr S = bc, det S=-1
for (b,c) in [(2,2),(1,2),(1,3),(2,3),(1,4)]:
    a=b*c*c
    Ss=[(i,isqrt(1+i*(b*c-i))) for i in range(0,b*c+1) if isqrt(1+i*(b*c-i))**2==1+i*(b*c-i)]
    for U in (a+1,a+2,a+3):
      for r in (1,2):
        P=[U,b]+[a,b]*r+[U]
        h,g,h2,t0=tvals_any(P)
        for k in range(3):
            t=t0+k*h
            D,y,n0,beta=sail(P,t)
            i,m=Ss[0]
            S=[[i,m],[m,b*c-i]]
            X=[[c*S[0][0],c*S[0][1]],[c*S[1][0],c*S[1][1]]]
            G=frame_gram(beta,1,X)
            d=det2(G); N=d.norm()
            J=Fr((U*U-a*U-c*c)*t+2*U-a,h)
            print((b,c,a),U,r,k,"t",t,"totpos",d.is_tot_pos(),"Ndet",N,"sq",isqrt(int(N))**2==N,"J?",J, "S list",Ss)
