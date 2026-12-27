import random, sys, math
from cm import *
from cm import _pari
from cmtest import run
from sympy import factorint, divisors
random.seed(int(sys.argv[1]))
def reps3(m):
    out=[]; r=math.isqrt(m)
    for a in range(-r,r+1):
        for b in range(-r,r+1):
            c2=m-a*a-b*b
            if c2<0: continue
            c=math.isqrt(c2)
            if c*c==c2:
                for cc in {c,-c}:
                    if math.gcd(math.gcd(a,b),cc)==1: out.append((a,b,cc))
    return out
tot=0; viol=0; chk=0; inner=0; ds=0; nsqf=0; stein=[]
tstart=__import__('time').time()
while __import__('time').time()-tstart<float(sys.argv[2]):
    D=random.randrange(1001,400000,4)
    if any(e>1 for e in factorint(D).values()): continue
    try: kf,t,P,beta,eps=setup(D)
    except AssertionError: continue
    if len(P)%2==1 or kf.norm(eps)!=-1: continue
    s=len(P)+1
    if s<5: continue
    dv=[d for d in divisors(D) if 1<d<D]
    if not dv: continue
    d1=random.choice(dv); d2=D//d1
    R1=reps3(d1); R2=reps3(d2)
    if not R1 or not R2: continue
    for _ in range(30):
        A=random.choice(R1); B=random.choice(R2)
        if any((a-b)%2 for a,b in zip(A,B)): continue
        s_,d1_,okd,nsq,twov,c_,v_=run(D,A,B)
        tot+=1; chk+=c_; viol+=v_+(not okd)+(not nsq)
        n=len(P); c=n//2
        inner+=sum(1 for (j,Q,a,b) in twov if j not in (0,n,c))
        # Steinitz: is d1_ram principal?
        if random.random()<0.05:
            bnf=pari_bnf=_pari.bnfinit(_pari('x^2-%d'%D),1)
            I=_pari.idealhnf(bnf,1)
            for p in factorint(d1): I=_pari.idealmul(bnf,I,_pari.idealprimedec(bnf,p)[0])
            stein.append(int(_pari.length(_pari.bnfisprincipal(bnf,I,0)) and any(int(x)!=0 for x in _pari.bnfisprincipal(bnf,I,0))))
print('lattices',tot,'Legendre checks',chk,'inner two-valued edges (N(d) square tested)',inner,'violations',viol)
print('d1_ram nonprincipal flags (1=nonprincipal):',stein)
