# independent check of Lemma M: a_k,b_k from the binary form directly; K by exact lambda^{4k} criterion; Binet identities
from fractions import Fraction as Fr
import mpmath; mpmath.mp.dps=400
def Fib(n):
    if n<0: return (-1)**((-n)+1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
lam=(1+mpmath.sqrt(5))/2
def Fform(v,u,t,x,y):  # homogenised f_t, degree 5
    B=v*v*x**3-(u*u+v*t)*x*x*y+(u*u-u*t)*x*y*y-y**3
    return (x*x-x*y-y*y)*B+x*y**4
mism=0; worst=0; worstb=0; Kdiff=[]
for m in range(11,402,2):
    v,u=Fib(m),Fib(m-1)
    # exact: lam^{4k} = (L+F sqrt5)/2 ; lam^{4k}*3.6 <= v^2  <=> 18(L + F sqrt5) <= 10 v^2
    def ok(k):
        L,F=Fib(4*k-1)+Fib(4*k+1),Fib(4*k); A=10*v*v-18*L  # need 18 F sqrt5 <= A
        return A>=0 and 324*F*F*5<=A*A
    K=0
    while ok(K+1): K+=1
    K2=0
    while 36*(Fib(4*K2+3)+Fib(4*K2+5))<=10*v*v: K2+=1
    if K!=K2: Kdiff.append((m,K,K2))
    ab={}
    for k in list(range(-K,0))+list(range(1,K+1)):
        X,Y=Fib(2*k-1),Fib(2*k)
        F0=Fform(v,u,0,-X,Y); F1=Fform(v,u,1,-X,Y)
        a,b=-F0,-(F1-F0)
        a2=v*v*X**3+u*u*X*X*Y+u*u*X*Y*Y+Y**3+X*Y**4; b2=X*Y*(v*X-u*Y)
        if (a,b)!=(a2,b2): mism+=1
        assert X*X+X*Y-Y*Y==1
        lhs=v*X-u*Y; rhs=v*lam**(-2*k)+Y*lam**(-m)
        if abs(lhs-rhs)>mpmath.mpf(10)**(-250)*(1+abs(lhs)): print("BINET",m,k,lhs,mpmath.nstr(rhs,20)); raise SystemExit
        ab[k]=(a,b)
    for k in range(1,K+1):
        a,b=ab[k]; assert a>0<b
        if k<K:
            a1,b1=ab[k+1]; assert a1>=8*a; r=Fr(b1,b); worstb=max(worstb,float(r)); assert r<Fr(33,10)
            Yp=Fib(2*k+2); e=Yp*lam**(2*k-m)/v; worst=max(worst,float(e))
    for k in range(-K,0):
        a,b=ab[k]; assert a>0>b
    ts=sorted(Fr(-a,b) for a,b in ab.values()); assert len(set(ts))==len(ts)
    assert 2*K+1>=m-4 and K+1>=(m-3)//2+((m-3)%2>0)
print('formula mismatches',mism,' K(lambda) vs K(Lucas) differ at',Kdiff)
print('max b ratio',worstb,' max Y\'delta lam^2k',worst)
