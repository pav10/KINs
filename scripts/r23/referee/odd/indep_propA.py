# Independent check of Prop A(ii): [Q_P]^2 = [f_D] (narrow, proper), pure Python reduction cycles + Cohen composition.
import random, sys
from math import isqrt, gcd
def egcd(a,b):
    if b==0: return (a,1,0) if a>=0 else (-a,-1,0)
    g,x,y=egcd(b,a%b); return g,y,x-(a//b)*y
def compose(f1,f2):  # Cohen Alg 5.4.7 (Shanks), primitive forms same disc
    a1,b1,c1=f1;a2,b2,c2=f2
    if a1>a2: a1,b1,c1,a2,b2,c2=a2,b2,c2,a1,b1,c1
    D=b1*b1-4*a1*c1
    s=(b1+b2)//2; n=b2-s
    if a2%a1==0: y1=0; d=a1
    else:
        d,u,v=egcd(a2,a1); y1=u
    if s%d==0: y2=-1;x2=0;d1=d
    else:
        d1,x2,y2=egcd(s,d); y2=-y2
    v1=a1//d1; v2=a2//d1; r=(y1*y2*n-x2*c2)%v1
    b3=b2+2*v2*r; a3=v1*v2; c3=(c2*d1+r*(b2+v2*r))//v1
    assert b3*b3-4*a3*c3==D
    return (a3,b3,c3)
def rho(f,D):
    a,b,c=f; s=isqrt(D); C=abs(c)
    # b' ≡ -b mod 2c
    if C>s:
        bp=(-b)%(2*C)
        if bp>C: bp-=2*C
    else:
        # sqrt(D)-2C < b' < sqrt(D), b' ≡ -b mod 2C
        bp=(-b)%(2*C); top=s if s*s<D else s-1
        bp=bp+((top-bp)//(2*C))*2*C
    return (c,bp,(bp*bp-D)//(4*c))
def isred(f,D):
    a,b,c=f; s2=D
    # |sqrt D - 2|a|| < b < sqrt D
    if b<=0 or b*b>=D: return False
    x=b; A2=2*abs(a)
    # sqrt D - A2 < b  and A2 - sqrt D < b
    return (x+A2)**2>D and (A2-x<0 or (A2-x)**2<D)
def red(f,D):
    k=0
    while not isred(f,D):
        f=rho(f,D); k+=1; assert k<10**5
    return f
def cyc(f,D):
    f=red(f,D); out=[f]; g=rho(f,D)
    while g!=f: out.append(g); g=rho(g,D); assert len(out)<10**6
    return set(out)
def equiv(f,g,D): return red(g,D) in cyc(f,D)
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
stats=dict(ok=0,inv_only=0,both=0,neither=0,skip=0,asym=0)
for it in range(3000):
    a=random.randint(1,12); c=random.randint(1,6); e=a*a+4*c*c
    g=random.randint(-60,60); h=random.randint(1,60)
    if gcd(g,h)!=1: stats['skip']+=1; continue
    A=g*g+a*g*h-c*c*h*h
    if A<=1 or isqrt(A)**2==A: stats['skip']+=1; continue
    q=(h,-2*g,h*c*c-a*g)
    if gcd(gcd(q[0],q[1]),q[2])!=1: stats['skip']+=1; continue
    D=4*A
    if a%2==0: E=e//4; b0=g+(a//2)*h
    else: E=e; b0=(g+a*h*pow(2,-1,e))%e
    fD=(E,2*b0,(b0*b0-A)//E); assert (b0*b0-A)%E==0
    fDi=(E,-2*b0,fD[2])
    qq=compose(q,q)
    x=equiv(qq,fD,D); y=equiv(qq,fDi,D)
    if x and not y: stats['ok']+=1; stats['asym']+=1
    elif x and y: stats['both']+=1
    elif y: stats['inv_only']+=1; print('INV ONLY',a,c,g,h)
    else: stats['neither']+=1; print('NEITHER',a,c,g,h,q,fD)
print(stats)
