# Lemma R small points via the CF of the roots of Q_P: convergents p/q of theta=(g±sqrt A)/h with n=Q_P(p,q) | l*gcd(X,Z)
import sys, json, itertools
from math import isqrt, gcd
sys.set_int_max_str_digits(0)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,X):
    L=[b]+[a,b]*r; return L[::-1]+list(X)+L
def walk(A,P0,Q0,N):
    # CF of (P0+sqrt A)/Q0, Q0 | A-P0^2 ; yields convergents
    sA=isqrt(A); P,Q=P0,Q0
    pm,p=0,1; qm,q=1,0
    for _ in range(N):
        # floor((P+sqrtA)/Q)
        aa=(P+sA)//Q if Q>0 else -((P+sA)//(-Q))-1
        # verify floor exactly: aa <= (P+sqrtA)/Q < aa+1
        pm,p=p,aa*p+pm; qm,q=q,aa*q+qm
        yield p,q
        P=aa*Q-P; Q=(A-P*P)//Q
def scan_shape(a,b,c,r,X,N=400):
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g; e=a*a+4*c*c
    if A<=0 or isqrt(A)**2==A or l==0: return []
    out=[]
    for P0,Q0 in ((g,h),(-g,-h)):
        for (p,q) in walk(A,P0,Q0,N):
            for (pp,qq) in ((p,q),(-p,q)):
                n=h*pp*pp-2*g*pp*qq+(h*c*c-a*g)*qq*qq
                if n==0: continue
                Xv=pp*pp+c*c*qq*qq; Zv=2*pp*qq+a*qq*qq
                if (l*Xv)%n==0 and (l*Zv)%n==0:
                    x=l*Xv//n; z=l*Zv//n; t=z+a; n0=x+c*c
                    if t>max(P) and n0>c*c and t%2==1:
                        assert h*n0-g*t==h2
                        out.append(t)
    return sorted(set(out))
if __name__=='__main__':
    a,b,c,r=map(int,sys.argv[1:5]); Vmax=int(sys.argv[5]); wlen=int(sys.argv[6]); wmax=int(sys.argv[7]); N=int(sys.argv[8])
    Ws=[()]
    if wlen>0:
        half=wlen//2
        Ws=[tuple(u)+tuple(u[::-1]) for u in itertools.product(range(1,wmax+1),repeat=half)]
    for W in Ws:
        for V in range(a+1,Vmax+1):
            X=(V,)+W+(V,)
            ts=scan_shape(a,b,c,r,X,N)
            if ts:
                print(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=list(W),P=shape(a,b,c,r,X),t=[str(t) for t in ts[:3]],tdig=[len(str(t)) for t in ts[:3]])),flush=True)
