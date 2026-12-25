# Independent test of Thm 2.2 / Lemma 2.1: F(k)=N(det(alpha_j I+mu_j X)) along t=t0+kh.
import random, sys
from core import *
from fractions import Fraction as Fr
import sympy as sp
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
K=sp.symbols('k')
nfr=0; nlin=0; bad=0; xsets={}
for trial in range(int(sys.argv[2]) if len(sys.argv)>2 else 60):
    half=[random.randint(1,12) for _ in range(random.randint(1,5))]
    P=half+half[::-1]; n=len(P); c=n//2
    t0,h=t0of(P)
    allX={}
    for kk in [40,41,80,200,1000]:
        t=t0+kk*h
        F,beta,(h_,g,h2),n0=sail(P,t)
        assert h_*h2-g*g==1
        for j in range(0,c):
            al,mu=beta[2*j-1],beta[2*j]
            assert F.totpos(al) and F.norm(mu)<0
            # positivity interval of lam (integers bounds)
            lo=0
            while F.totpos(F.add(al,F.sc(lo-1,mu))): lo-=1
            hi=0
            while F.totpos(F.add(al,F.sc(hi+1,mu))): hi+=1
            S=set()
            for x1 in range(lo-1,hi+2):
                for x2 in range(lo-1,hi+2):
                    for m in range(0,hi-lo+3):
                        if m==0 and x1==x2: continue
                        g11=F.add(al,F.sc(x1,mu)); g22=F.add(al,F.sc(x2,mu)); g12=F.sc(m,mu)
                        d=F.add(F.mul(g11,g22),F.sc(-1,F.mul(g12,g12)))
                        if F.totpos(g11) and F.totpos(d): S.add((x1,x2,m))
            allX.setdefault(j,[]).append(S)
    for j in range(c):
        U=set().union(*allX[j]); xsets[(tuple(P),j)]=[len(s) for s in allX[j]]
        for (x1,x2,m) in U:
            # symbolic: det G = A y^2 + B y + C with alpha=a0+a1 y, mu=m0+m1 y
            F,beta,_,_=sail(P,t0)  # beta coefficients independent of t
            a0,a1=beta[2*j-1]; m0,m1=beta[2*j]
            y=sp.symbols('y')
            al=a0+a1*y; mu=m0+m1*y
            Gd=sp.expand((al+x1*mu)*(al+x2*mu)-m*m*mu*mu)
            t=t0+K*h; n0=sp.together((t*g+h2)/h)
            Fk=sp.expand(sp.resultant(y**2-t*y-n0,Gd,y))
            pol=sp.Poly(Fk,K); deg=pol.degree(); nfr+=1
            detX=x1*x2-m*m
            if deg<=1:
                nlin+=1
                if not (j==0 and detX==0): bad+=1; print('LIN unexpected',P,j,(x1,x2,m),Fk)
            else:
                lc=pol.LC(); dsc=sp.discriminant(pol)
                if deg!=2 or lc<=0 or dsc==0: bad+=1; print('BAD',P,j,(x1,x2,m),deg,lc,dsc)
            # spot check exact norm at a k
            kk=7; tt=t0+kk*h; Fq,bq,_,_=sail(P,tt)
            al2,mu2=bq[2*j-1],bq[2*j]
            g11=Fq.add(al2,Fq.sc(x1,mu2)); g22=Fq.add(al2,Fq.sc(x2,mu2)); g12=Fq.sc(m,mu2)
            dd=Fq.add(Fq.mul(g11,g22),Fq.sc(-1,Fq.mul(g12,g12)))
            if Fq.norm(dd)!=Fk.subs(K,kk): bad+=1; print('NORM mismatch')
print('frames',nfr,'linear',nlin,'bad',bad)
mx=max(max(v) for v in xsets.values()); print('max #X per edge at any k',mx)
grow=[(k,v) for k,v in xsets.items() if v[-1]>v[0]+0]
print('edges where #X at k=1000 exceeds k=40:',len(grow), grow[:5])
