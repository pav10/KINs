import sympy as sp, math
from fractions import Fraction as Fr
from scanr import Pr, fib
x,y,s=sp.symbols('x y s')
def line(m, rfun=lambda u,v: Fr(u+2*v,2*v)):
    v=fib(m); u=fib(m-1)
    r=rfun(u,v); p=Pr(r,u,v)
    A=(Fr(0),Fr(u,v)); B=p
    # line a*q2+b*q1=c through A,B, primitive integers
    d2=B[0]-A[0]; d1=B[1]-A[1]
    # normal (a,b) = (d1,-d2) scaled
    a,b=d1,-d2; c=a*A[0]+b*A[1]
    L=math.lcm(a.denominator,b.denominator,c.denominator)
    a,b,c=int(a*L),int(b*L),int(c*L); g=math.gcd(math.gcd(a,b),c); a,b,c=a//g,b//g,c//g
    print("a,b,c gcd", math.gcd(a,b), math.gcd(a,v), math.gcd(b,v), "v",v); assert math.gcd(a,b)==1
    # integer point: a q2 + b q1 = c ; direction (b,-a)
    # extended gcd
    def eg(a,b):
        if b==0: return (1,0) if a>0 else (-1,0)
        x1,y1=eg(b,a%b); return (y1, x1-(a//b)*y1)
    X0,Y0=eg(a,b); q20,q10=X0*c,Y0*c
    assert a*q20+b*q10==c
    # choose orientation so that direction is good (q1 increasing roughly with delta>-0.38)
    dq2,dq1=b,-a
    if dq1<0: dq2,dq1=-dq2,-dq1
    # shift base point to make it 'centered' near A: s0 = round
    return v,u,(q20,q10),(dq2,dq1),r
if __name__=='__main__':
    for m in (11,13,17,19,23):
        v,u,q0,d,r=line(m)
        q2=q0[0]+s*d[0]; q1=q0[1]+s*d[1]
        n1=sp.expand(q1*v+q2*(v-u)-u)
        P=(x**2-x*y-y**2)*(x-y); Q=q2*x**2+q1*x*y+(1-q2-q1)*y**2
        F=sp.expand(v*n1*P+y*Q)
        D=sp.discriminant(sp.Poly(F.subs(y,1),x))
        fl=sp.factor_list(D)
        print('m',m,'v',v,'dir',d,'delta=%.4f'%(d[0]/d[1]),'n1=',n1)
        for fa,e in fl[1]: print('   ',e,sp.factor(fa) if sp.degree(fa,s)<2 else fa, 'disc' , sp.factorint(sp.discriminant(fa,s)) if sp.degree(fa,s)==2 else '')
        print('   const',sp.factorint(fl[0]))
