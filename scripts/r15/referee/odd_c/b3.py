import sys; sys.path.insert(0,'.')
from fractions import Fraction as F
from math import isqrt
from qd import Q
from cert import continuants
fails=0; cnt=0
for (b,c) in [(1,2),(2,2),(1,3),(3,2),(1,4),(2,3),(5,2),(1,6)]:
    a=b*c*c
    Ss=[(i,isqrt(1+i*(b*c-i))) for i in range(0,b*c) if isqrt(1+i*(b*c-i))**2==1+i*(b*c-i)]
    for r in (1,2,3):
        for U in (a+1,a+2,a+5):
            P=[U,b]+[a,b]*r+[U]; n=len(P)
            h,g,_,h2=continuants(P); t0=(-h2*pow(g,-1,h))%h
            for k in range(1,4):
                t=t0+k*h; n0=(t*g+h2)//h; Dp=t*t+4*n0
                if isqrt(Dp)**2==Dp: continue
                y=Q(Dp,F(t,2),F(1,2))
                seq=[t]+(P+[t])*4; beta=[Q(Dp,1),y]
                for i in range(1,3*n): beta.append(beta[-1]*seq[i]+beta[-2])
                Bt=lambda i: beta[i+1]
                eps=Bt(n); assert eps.norm()==1
                dU=U*U-a*U-c*c; J=F(dU*t+2*U-a,h)
                for (i,m) in Ss:
                    for j in range(0,r+2):
                        al=Bt(2*j-1); mu=Bt(2*j)
                        if j==0: al=al+mu*(U-a)
                        G=[[al+mu*(c*i),mu*(c*m)],[mu*(c*m),al+mu*(c*(b*c-i))]]
                        det=G[0][0]*G[1][1]-G[0][1]*G[1][0]
                        cnt+=1
                        ok = J.denominator==1 and det.norm()==J*J and det==eps*J and G[0][0].totpos() and det.totpos()
                        # step identity: Gram of S^{j-1} basis equals frame at j (check j vs j+1 via S)
                        if not ok: fails+=1; print("FAIL",b,c,r,U,k,i,j)
print("cases",cnt,"fails",fails)
