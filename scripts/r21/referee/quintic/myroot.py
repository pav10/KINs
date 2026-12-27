# Independent exact-rational interval check of Lemma 2 + layer constants (auditor's own code).
# Variables: s in box, phi in [1/lam - e0, 1/lam], eps in [0,e0], e0 = 1/V0^2; lam enclosed via sqrt5 bounds from isqrt.
import sys
from fractions import Fraction as Fr
from math import isqrt
V0=int(sys.argv[1]); N=int(sys.argv[2]); S0,S1=Fr(43,100),Fr(55,100)
P=10**30; r=isqrt(5*P*P); R5=(Fr(r,P),Fr(r+1,P))           # sqrt5 enclosure
LAM=((1+R5[0])/2,(1+R5[1])/2); IL=((R5[0]-1)/2,(R5[1]-1)/2) # 1/lam = lam-1
e0=Fr(1,V0*V0)
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[1],-a[0])
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]; return (min(p),max(p))
def c(x): return (Fr(x),Fr(x))
def div(a,b): assert b[0]>0 or b[1]<0; return mul(a,(1/b[1],1/b[0]))
PHI=(IL[0]-e0,IL[1]); E=(Fr(0),e0)
def q(x,s): return add(sub(mul(x,x),mul(add(mul(PHI,PHI),s),x)),mul(PHI,sub(PHI,s)))
def g(x,s): # f/v^2
    return add(mul(sub(sub(mul(x,x),x),c(1)),sub(mul(x,q(x,s)),E)),mul(E,x))
def roots_q(s):  # exact-ish float guesses
    import math
    p=float(IL[0]); B=p*p+s; C=p*(p-s); d=math.sqrt(B*B-4*C); return (B-d)/2,(B+d)/2
ok=True; W={'L4':0,'L3':0,'sp':99}
for j in range(N):
    sa=S0+(S1-S0)*j/N; sb=S0+(S1-S0)*(j+1)/N; s=(sa,sb)
    A=roots_q(float(sa)); B=roots_q(float(sb))
    lo3,hi3=min(A[0],B[0]),max(A[0],B[0]); lo4,hi4=min(A[1],B[1]),max(A[1],B[1])
    d=0.006
    a1=Fr(round((lo3-d)*10**5),10**5); a2=Fr(round((hi3+d)*10**5),10**5)
    b1=Fr(round((lo4-d)*10**5),10**5); b2=Fr(round((hi4+d)*10**5),10**5)
    c0=mul(PHI,sub(PHI,s)); assert c0[0]>0
    # psi_2: x = h = 3 eps/c0 -> v^2 h q(h) - 1 = 2 - 3(phi^2+s)h/c0 + 3h^2/c0, h in [0, 3 e0/c0_lo]
    hmax=3*e0/c0[0]; H=(Fr(0),hmax)
    Bh=add(sub(c(2),div(mul(c(3),mul(add(mul(PHI,PHI),s),H)),c0)),div(mul(c(3),mul(H,H)),c0))
    fh=add(mul(sub(sub(mul(H,H),H),c(1)),Bh),H)
    th=Fr(2,5); X5=(LAM[0]-th*e0,LAM[1])
    f5=add(mul(mul(c(-th),sub(R5,mul(c(th),E))),sub(mul(X5,q(X5,s)),E)),X5)
    conds=[fh[1]<0, g(c(a1),s)[1]<0, g(c(a2),s)[0]>0, g(c(b1),s)[0]>0, g(c(b2),s)[1]<0, f5[1]<0,
           hmax<a1, a1<a2<b1<b2, b2<LAM[0]-th*e0, -IL[0]+e0<0]
    if not all(conds): print('FAIL',j,conds); ok=False; continue
    box=[(-IL[1],-IL[0]+e0),(Fr(0),hmax),(a1,a2),(b1,b2),(LAM[0]-th*e0,LAM[1])]
    def dist(i,k):
        A,B=box[i],box[k]; dd=max(B[0]-A[1],A[0]-B[1]); assert dd>0; return dd
    def L(ix):
        return sum(1/eval('*'.join(['1']+[f'dist({i},{k})' for k in ix if k!=i])) for i in ix)
    L4=L([0,1,2,3,4]); L3=L([0,2,3,4]); sp=max(dist(0,cc)*dist(cc,4) for cc in (2,3))
    W['L4']=max(W['L4'],L4); W['L3']=max(W['L3'],L3); W['sp']=min(W['sp'],sp)
print('ok',ok,{k:float(x) for k,x in W.items()})
print('z4:',0.54*float(W['L4'])<V0,' z3:',0.54*float(W['L3'])<V0,' z2:',0.54<float(W['sp']))
