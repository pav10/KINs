# Lemma R: admissible Pell points of a t-flanked run shape <-> Q_P(p,q) = n, n | l_P * gcd(X,Z) (n | e*l_P)
import sys, json
sys.set_int_max_str_digits(0)
from math import gcd, isqrt
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,V,W):
    L=[b]+[a,b]*r; return L[::-1]+[V]+list(W)+[V]+L
def divisors(n):
    n=abs(n); f=pari.factor(n); ps=[int(x) for x in f[0]]; es=[int(x) for x in f[1]]
    ds=[1]
    for p,e in zip(ps,es): ds=[d*p**k for d in ds for k in range(e+1)]
    return ds
def points(a,b,c,r,V,W,K=60,tmax_digits=400,parity=None):
    P=shape(a,b,c,r,V,W); h,g,g2,h2=matP(P); assert g==g2 and h*h2-g*g==1
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g; e=a*a+4*c*c
    Q=(h,-2*g,h*c*c-g*a)
    assert Q[1]**2-4*Q[0]*Q[2]==4*A
    if A<=0 or isqrt(4*A)**2==4*A: return dict(P=P,A=A,l=l,note='A<=0 or square'),[]
    q=pari(f'Qfb({Q[0]},{Q[1]},{Q[2]})')
    u=pari(f'quadunit({4*A})'); 
    if int(pari.norm(u))==-1: u=u*u
    T=int(pari.trace(u)); U=int(pari.polcoef(pari.lift(u),1)) if False else None
    # u = (T + U sqrt(4A))/2 : get U from norm
    Nn=1; U=isqrt((T*T-4)//(4*A)); assert T*T-4*A*U*U==4
    a0,b0,c0=Q
    M=((T-b0*U)//2, -c0*U, a0*U, (T+b0*U)//2)
    assert (T-b0*U)%2==0
    Mi=(M[3],-M[1],-M[2],M[0])
    sg=1 if l>0 else -1
    found=[]
    nsol=0
    for d in divisors(e*l):
        n=sg*d
        sols=pari.qfbsolve(q,n,1)
        for s in sols:
            p0,q0=int(s[0]),int(s[1]); nsol+=1
            for (pp,qq) in ((p0,q0),):
                for Mat in (M,Mi):
                    x_,y_=pp,qq
                    for k in range(K):
                        X=x_*x_+c*c*y_*y_; Z=2*x_*y_+a*y_*y_
                        if (l*X)%n==0 and (l*Z)%n==0:
                            x=l*X//n; z=l*Z//n; t=z+a; n0=x+c*c
                            if t>max(max(P),a) and n0>0 and (parity is None or t%2==parity):
                                assert h*n0-g*t==h2
                                F=x*x+a*x*z-c*c*z*z; assert isqrt(F)**2==F
                                found.append(t)
                        if len(str(abs(x_)))>tmax_digits: break
                        x_,y_=Mat[0]*x_+Mat[1]*y_, Mat[2]*x_+Mat[3]*y_
    found=sorted(set(found))
    info=dict(P=P,h=h,A=A,l=l,e=e,regdig=len(str(T)),nsol=nsol)
    return info,found
if __name__=='__main__':
    a,b,c,r=map(int,sys.argv[1:5]); Vs=eval(sys.argv[5]); Ws=eval(sys.argv[6])
    for V in Vs:
        for W in Ws:
            info,f=points(a,b,c,r,V,W)
            odd=[t for t in f if t%2==1]
            print(json.dumps(dict(abc=(a,b,c),r=r,V=V,W=W,A_dig=len(str(info.get('A'))),l=info.get('l'),reg=info.get('regdig'),nsol=info.get('nsol'),
              tmin=[len(str(t)) if t>10**30 else t for t in f[:3]],todd=[len(str(t)) if t>10**30 else t for t in odd[:3]])),flush=True)
