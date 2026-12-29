# Independent check (auditor): D = 1 mod 4. Elements as (a,b) meaning (a + b sqrt D)/2, a = b mod 2.
# (1) brute-force indecomposables in a fundamental domain for eta (no CF), (2) CF of theta via floor of (A+B sqrtD)/C,
# (3) (Nalpha') 2N(alpha_k) = (-1)^{k+1} Q_{k+1}, (I1') N(beta_{j,t}) = (D-u^2)/(2Q_{j+1}), set equality mod eta.
import sys
from math import isqrt
from fractions import Fraction
def sqf(n): return all(n%(d*d) for d in range(2,isqrt(n)+1))
def flo(A,B,C,D):  # floor((A+B sqrt D)/C), C>0, B>=0
    n=(A+isqrt(B*B*D))//C
    while not (B*B*D >= (n*C-A)**2 or n*C-A<=0): n-=1
    while (n+1)*C-A<=0 or B*B*D >= ((n+1)*C-A)**2: n+=1
    return n
def gt0(a,b,D):  # (a+b sqrtD)/2 > 0
    if a>=0 and b>=0: return a>0 or b>0
    if a<=0 and b<=0: return False
    return (a*a>b*b*D) if a>0 else (b*b*D>a*a)
def tp(a,b,D): return gt0(a,b,D) and gt0(a,-b,D)
def mul(x,y,D): return ((x[0]*y[0]+D*x[1]*y[1])//2,(x[0]*y[1]+x[1]*y[0])//2)
def norm(x,D): return (x[0]*x[0]-D*x[1]*x[1])//4
def fundunit(D,bmax=10**9):
    b=1
    while b<=bmax:
        for s in (-4,4):
            a2=D*b*b+s
            a=isqrt(a2)
            if a*a==a2 and (a-b)%2==0: return (a,b)
        b+=1
    return None
def indecomp(x,D):
    a,b=x
    for c in range(1,a):
        lo=-((c*c)//1); 
        dm=isqrt((c*c)//D)+1
        for d in range(-dm,dm+1):
            if (c-d)%2: continue
            if tp(c,d,D) and tp(a-c,b-d,D): return False
    return True
def key(x,eta,D):  # exact canonical rep: minimal trace in eta-orbit, ties -> larger b
    etai=(eta[0],-eta[1])
    y=x
    while True:
        moved=False
        for z in (mul(y,eta,D),mul(y,etai,D)):
            if (z[0],-z[1])<(y[0],-y[1]): y=z;moved=True;break
        if not moved: return y
bad=0;nf=0
Dmax=int(sys.argv[1]); etamax=int(sys.argv[2])
for D in range(5,Dmax,4):
    if not sqf(D): continue
    eps=fundunit(D,etamax)
    if eps is None: continue
    eta=eps if norm(eps,D)==1 else mul(eps,eps,D)
    if eta[0] > 2*etamax: continue
    nf+=1
    # CF of theta=(-1+sqrtD)/2 as (A+B sqrtD)/C
    A,B,C=-1,1,2; a=[];X=[]
    for k in range(80):
        n=flo(A,B,C,D); a.append(n); X.append((A,B,C))
        # x' = 1/(x-n) = C/(A-nC + B sqrtD) = C(A-nC - B sqrtD)/((A-nC)^2-B^2 D)
        A2=A-n*C; den=A2*A2-B*B*D
        A,B,C=C*A2,-C*B,den
        if C<0: A,B,C=-A,-B,-C
        g=0
        from math import gcd
        g=gcd(gcd(abs(A),abs(B)),C); A//=g;B//=g;C//=g
    # period s of a_1..
    s=next(p for p in range(1,40) if all(a[1+i]==a[1+i+p] for i in range(30)) )
    # Q_k: x_k = (P+sqrtD)/Q -> Q = C/B (B>0)
    Qk=[];Pk=[]
    for (A_,B_,C_) in X:
        assert B_!=0
        if B_<0: A_,B_,C_=-A_,-B_,-C_
        Pk.append(Fraction(A_,B_)); Qk.append(Fraction(C_,B_))
    # convergents, alpha_k = p_k + q_k omega -> (2p+q, q)
    pq={-1:(1,0)}; pm,qm=1,0; p0,q0=a[0],1; pq[0]=(p0,q0)
    for i in range(1,60):
        p=a[i]*p0+pm;q=a[i]*q0+qm;pq[i]=(p,q);pm,qm,p0,q0=p0,q0,p,q
    al=lambda k:(2*pq[k][0]+pq[k][1],pq[k][1])
    for k in range(-1,50):
        if 2*norm(al(k),D)!=(-1)**(k+1)*Qk[k+1]: bad+=1;print('Nalpha',D,k)
    se=s if s%2==0 else 2*s
    fs=set()
    for j in range(0,se,2):
        Q,P=Qk[j+1],Pk[j+1]
        for t in range(a[j+1]):
            x=(al(j-1)[0]+t*al(j)[0],al(j-1)[1]+t*al(j)[1])
            u=Q*t-P
            if norm(x,D)!=(D-u*u)/(2*Q): bad+=1;print('I1',D,j,t)
            if not tp(*x,D): bad+=1;print('tp',D)
            fs.add(key(x,eta,D))
    # brute force domain: alpha/alpha' in [1/sqrt(eta), sqrt(eta)) wrt eta^2?  key() uses ratio in [eta^{-1}, eta) (eta multiplies ratio by eta^2)
    from math import sqrt
    e=((eta[0]+eta[1]*sqrt(D))/2)
    amax=int(2*sqrt(D/4)*(sqrt(e)+1/sqrt(e)))+2
    bf=set()
    for aa in range(1,amax+1):
        bm=isqrt(aa*aa//D)+1
        for bb in range(-bm,bm+1):
            if (aa-bb)%2 or not tp(aa,bb,D): continue
            y=(aa,bb)
            if key(y,eta,D)!=y: continue
            if norm(y,D)*4>D: continue   # DS bound (imported); only prunes
            if indecomp(y,D): bf.add(y)
    if bf!=fs: bad+=1;print('SET',D,sorted(bf),sorted(fs))
print('fields',nf,'violations',bad)
