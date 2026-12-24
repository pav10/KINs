"""Checks for Lemma A / Theorem A.  (i) symbolic: multiplication table in the basis (1, phi, theta), D(t) = det[l_t(b_i b_j)];
(ii) numeric (mpmath, a = 3..60): the functionals (t,1,0), t in {1, a, a-1(as (1,a-1,0)), ab-1}, are positive combinations of the embeddings;
(iii) brute force (a = 3..9): every totally positive c+m*phi+n*theta with level a*c+m < 2a is in the list of Lemma A."""
from sympy import symbols, expand, rem, Poly, Matrix, factor
import mpmath as mp
a,y,t=symbols('a y t'); b=2*a+3; f=expand(y*(y-a)*(y-b)-1); phi=a-y; theta=y*(y-a)
def cmn(h):
    p=Poly(rem(expand(h),f,y),y); c0,c1,c2=[p.coeff_monomial(s) for s in (1,y,y**2)]
    return [expand(c0+(c1+a*c2)*a), expand(-(c1+a*c2)), expand(c2)]
B=[1,phi,theta]
print('phi^2 =',cmn(phi*phi),' phi*theta =',cmn(phi*theta),' theta^2 =',cmn(theta*theta))
lt=lambda v: t*v[0]+v[1]
D=Matrix(3,3,lambda i,j: lt(cmn(B[i]*B[j]))).det()
print('D(t) =',expand(D),'; D(a) =',expand(D.subs(t,a)),'; D(1) =',expand(D.subs(t,1)))
print('D(a) - (2a-1)^3 =',expand(D.subs(t,a)-(2*a-1)**3),' (positive for a>=3)')
print('u*e_j - phi*(b-j-rho):',cmn((y-a)*(y-b)*(1+symbols("j")*theta)-phi*(b-symbols("j")-y)))
mp.mp.dps=40
for A in list(range(3,61)):
    bb=2*A+3; rts=sorted(mp.polyroots([1,-(A+bb),A*bb,-1],maxsteps=200,extraprec=200),key=lambda z: mp.re(z)); rts=[mp.re(z) for z in rts]
    S=mp.matrix([[1,1,1],[A-r for r in rts],[r*(r-A) for r in rts]])   # columns = embeddings of (1,phi,theta)
    for T in ((1,1,0),(A,1,0),(1,A-1,0),(A*bb-1,1,0),(A-1,0,1)):
        lam=mp.lu_solve(S,mp.matrix(T))
        assert all(l>0 for l in lam),(A,T,lam)
    assert rts[1]>A-mp.mpf(1)/(A+1) and rts[2]>bb
print('positivity of (1,1,0),(a,1,0),(1,a-1,0),(ab-1,1,0),(a-1,0,1): OK for a=3..60')
for A in range(3,10):
    bb=2*A+3; rts=sorted([mp.re(z) for z in mp.polyroots([1,-(A+bb),A*bb,-1],maxsteps=200,extraprec=200)])
    bad=0; cnt=0
    for c in range(-3,4):
        for m in range(-3*A*A,3*A*A+1):
            if A*c+m>=2*A or A*c+m<=0: continue
            for n in range(-2*A-10,2*A+11):
                if (c,m,n)==(0,0,0): continue
                if all(c+m*(A-r)+n*r*(r-A)>mp.mpf(10)**-20 for r in rts):
                    cnt+=1
                    ok=(c==1 and 0<=m<=A-1 and ((1<=n<=A+3) or (m==0 and n==0))) or (c==0 and n==1 and A<=m<=2*A-1)
                    bad+=not ok
    assert bad==0 and cnt==A*(A+3)+1+A, (A,bad,cnt)
print('Lemma A brute force a=3..9: OK (count = a(a+3) + 1 + a)')
