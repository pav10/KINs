import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, random, math
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
from collections import Counter
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
random.seed(11)
cnt=Counter()
for t in range(800):
    h0=random.randint(1,5); half=[random.randint(1,random.choice([3,6,12])) for _ in range(h0)]
    P=half+half[::-1]
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; c=S['c']
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    ip=lambda a,b: -det2(tau(a),b)
    V=[S['edges'][k][0] for k in range(c)]+[S['alc']]
    m=[k for k in range(c+1) if ip(V[k],V[k])==1][0]
    pts=points(S,0)
    for j in range(c):
        al,mu,u=S['edges'][j]
        for X in frames(S,j):
            x1,a,x2=X
            if a==0: continue
            tr=x1+x2; dd=x1*x2-a*a; disc=tr*tr-4*dd
            if int(math.isqrt(disc))**2==disc: continue
            lp=(tr+math.sqrt(disc))/2; lm=(tr-math.sqrt(disc))/2
            Lp=(al[0]+lp*mu[0],al[1]+lp*mu[1]); Lm=(al[0]+lm*mu[0],al[1]+lm*mu[1])
            s=1 if det2(Lm,Lp)>0 else -1
            inK=lambda x: s*det2(Lm,x)>1e-9*abs(x[0]+x[1]) and s*det2(x,Lp)>1e-9*abs(x[0]+x[1])
            Q=lambda u1,u2:((u1*u1+u2*u2)*al[0]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[0], (u1*u1+u2*u2)*al[1]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[1])
            def gform(w):
                A=ip(w,Q(1,0)); C=ip(w,Q(0,1)); B2=ip(w,Q(1,1))-A-C; return A,B2,C
            def rep1(w):
                A,B2,C=gform(w); d=A*C-(B2*B2)//4
                if d==1: return 2
                # classical pd form represents 1 iff reduced form has A=1
                a_,b_,c_=A,B2//2,C
                while True:
                    if c_<a_: a_,c_=c_,a_
                    k=round(b_/a_)
                    b2=b_-k*a_; c2=c_-2*k*b_+k*k*a_
                    if (b2,c2)==(b_,c_) : break
                    b_,c_=b2,c2
                    if c_>=a_ and abs(2*b_)<=a_: break
                return 1 if a_==1 else 0
            for k in range(c+1):
                if inK(V[k]):
                    r=rep1(V[k])
                    cnt[('inK',k-m,r)]+=1
print(sorted(cnt.items()))
