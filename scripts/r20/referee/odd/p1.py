from sympy import symbols, Matrix, expand, factor, simplify, Rational, sqrt, integer_nthroot
import random
b,c,V,w1,w2,k=symbols('b c V w1 w2 k')
M=lambda x: Matrix([[x,1],[1,0]])
def prod(P):
    R=Matrix.eye(2)
    for x in P: R=R*M(x)
    return R
a=b*c**2
T=M(a)*M(b)
Q=Matrix([[-c**2,a/2],[a/2,1]])
N=M(b)*Q*M(b)
print('T^T N T - N =',simplify(T.T*N*T-N), ' detQ=',factor(Q.det()))
def check(av,bv,cv,r,X,sym=True):
    L=[bv]+[av,bv]*r
    P=L[::-1]+X+L
    MP=prod(P); h,g,g2,h2=MP[0,0],MP[0,1],MP[1,0],MP[1,1]
    assert expand(g-g2)==0 and expand(h*h2-g**2-1)==0
    t=g*h2+k*h; n0=h2**2+k*g
    assert expand(h*n0-g*t-h2)==0
    x=n0-cv**2; z=t-av
    F=expand(x**2+av*x*z-cv**2*z**2)
    A=F.coeff(k,2);B=F.coeff(k,1);C=F.coeff(k,0)
    e=av**2+4*cv**2
    lP=expand(h2-cv**2*h+av*g)
    MX=prod(X); NN=N.subs({b:bv,c:cv})
    ok=[expand(A-(g**2+av*g*h-cv**2*h**2))==0, expand(B*B-4*A*C-e*lP**2)==0,
        expand(lP-(MX*NN).trace())==0]
    return ok, factor(lP), A
# symbolic digits: b,c symbolic? use symbolic V,w with numeric (a,b,c) and symbolic (b,c) with numeric V
for (av,bv,cv) in [(4,4,1),(9,1,3),(8,2,2),(18,2,3),(12,3,2)]:
    for r in range(0,4):
        for X in ([V,V],[V,w1,w1,V],[V,w1,w2,w2,w1,V]):
            ok,l,A=check(av,bv,cv,r,X)
            assert all(ok),(av,bv,cv,r,X,ok)
        print(av,bv,cv,'r<=3 ok; l_P(V,V)=',check(av,bv,cv,0,[V,V])[1],' l_P(V,w,w,V)=',check(av,bv,cv,0,[V,w1,w1,V])[1])
# fully symbolic b,c with V symbolic, r=0,1,2
for r in range(3):
    L=[b]+[a,b]*r; X=[V,V]; P=L[::-1]+X+L
    MP=prod(P); h,g,h2=MP[0,0],MP[0,1],MP[1,1]
    t=g*h2+k*h; n0=h2**2+k*g; x=n0-c**2; z=t-a
    F=expand(x**2+a*x*z-c**2*z**2); A=F.coeff(k,2);B=F.coeff(k,1);C=F.coeff(k,0)
    lP=expand(h2-c**2*h+a*g)
    print('sym r',r, expand(B*B-4*A*C-(a**2+4*c**2)*lP**2)==0, expand(A-(g**2+a*g*h-c**2*h**2))==0,'lP=',factor(lP))
