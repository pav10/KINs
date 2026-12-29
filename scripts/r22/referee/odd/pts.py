# Independent exact existence test of admissible Pell points (Lemma R) via qfbsolve orbits + automorph mod 2n
import sys; sys.set_int_max_str_digits(0)
import sys
from math import isqrt, gcd
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,X):
    L=[b]+[a,b]*r; return L[::-1]+list(X)+L
def analyse(a,b,c,r,X,verbose=True):
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g; e=a*a+4*c*c
    al,be,ga=h,-2*g,h*c*c-a*g
    Q=lambda p,q: al*p*p+be*p*q+ga*q*q
    u=pari.quadunit(4*A); T=int(2*pari.real(u)) if False else None
    # quadunit returns w = x + y*omega for disc 4A: omega = sqrt(A); norm may be -1
    x0=int(pari.real(u)); y0=int(pari.imag(u))
    if x0*x0-A*y0*y0==-1: x0,y0=x0*x0+A*y0*y0,2*x0*y0
    assert x0*x0-A*y0*y0==1
    Tt,U=2*x0,y0   # eps=(T+U sqrt(4A))/2
    M=((Tt-be*U)//2,-ga*U,al*U,(Tt+be*U)//2)
    assert (Tt-be*U)%2==0
    m11,m12,m21,m22=M
    import random
    for _ in range(3):
        p,q=random.randint(-99,99),random.randint(-99,99)
        assert Q(m11*p+m12*q,m21*p+m22*q)==Q(p,q)
    res=[]
    N=abs(l*e)
    divs=[int(d) for d in pari.divisors(N)]
    for d in divs:
      for n in (d,-d):
        if n*l<0 and not (c==1): pass
        sols=pari.qfbsolve(pari.Qfb(al,be,ga),n,1)
        for sv in sols:
            p0,q0=int(sv[0]),int(sv[1]); assert Q(p0,q0)==n and gcd(p0,q0)==1
            mod=2*abs(n)
            seen={}; p,q=p0%mod,q0%mod; j=0
            good=[]
            while (p,q) not in seen:
                seen[(p,q)]=j
                Xv=(p*p+c*c*q*q)%mod; Zv=(2*p*q+a*q*q)%mod
                if (l*Xv)%abs(n)==0 and (l*Zv)%abs(n)==0:
                    # exact parity of t: need lZ/n mod 2 -> lZ mod 2n
                    zq=((l*Zv)%mod)//abs(n)*(1 if n>0 else -1)
                    tpar=(zq+a)%2
                    xs=1 if (l//abs(l))*(n//abs(n))>0 else -1
                    good.append((j,tpar,xs))
                p,q=(m11*p+m12*q)%mod,(m21*p+m22*q)%mod; j+=1
            per=j
            if good: res.append(dict(n=n,rep=(p0,q0),period=per,good=good[:6],ngood=len(good)))
    sA=isqrt(A)
    return dict(A=A,sqrtA=sA,l=l,e=e,eps_digits=len(str(Tt)),res=res)
if __name__=='__main__':
    a,b,c=map(int,sys.argv[1:4]); X=tuple(map(int,sys.argv[4].split(','))); rs=list(map(int,sys.argv[5].split(',')))
    for r in rs:
        d=analyse(a,b,c,r,X)
        odd=[x for x in d['res'] if any(t==1 and s>0 for _,t,s in x['good'])]
        even=[x for x in d['res'] if any(t==0 and s>0 for _,t,s in x['good'])]
        print('r',r,'Adig',len(str(d['A'])),'sqrtA<640?',d['sqrtA']<640,'epsdig',d['eps_digits'],'#orbit-classes passing cong',len(d['res']),
              'odd-t(x>0):',[(x['n'],x['rep']) for x in odd][:5],'even-t(x>0):',[(x['n']) for x in even][:8],flush=True)
