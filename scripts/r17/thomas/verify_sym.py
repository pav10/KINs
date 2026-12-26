"""Symbolic checks for Lemma W (proofs.txt): generic integer symbols, f = x(x-a)(x-b)-1, b = 2a+3."""
import sympy as sp
x,a=sp.symbols('x a'); b=2*a+3
mu,nu=sp.symbols('mu nu')
m=sp.symbols('m1:4'); n=sp.symbols('n1:4')
b1=sp.symbols('b11 b21 b31'); b2=sp.symbols('b12 b22 b32')
mm={(0,1):sp.Symbol('m12'),(0,2):sp.Symbol('m13'),(1,2):sp.Symbol('m23')}
nn={(0,1):sp.Symbol('n12'),(0,2):sp.Symbol('n13'),(1,2):sp.Symbol('n23')}
def L4():
    M=sp.zeros(4,4)
    for i in range(3):
        M[i,i]=m[i]-x*n[i]-(x**2-b*x)
        M[i,3]=M[3,i]=b1[i]-x*b2[i]
        for j in range(i+1,3):
            M[i,j]=M[j,i]=mm[(i,j)]-x*nn[(i,j)]
    M[3,3]=mu-nu*x
    return M
M=L4()
d4=sp.Poly(sp.expand(M.det()),x)
c=d4.all_coeffs()
assert d4.degree()==7 and sp.simplify(c[0]-nu)==0
e=[nu*n[i]-b2[i]**2 for i in range(3)]
# x^6 coefficient of nu f^2 (x - z0) is -nu(2(a+b)) - nu z0 ; solve nu z0
nz0=sp.expand(-c[1]-2*(a+b)*nu)
assert sp.expand(nz0-(mu+3*nu-sum(e)))==0
print('4x4: degree 7, leading nu, nu*zeta0 = mu + 3nu - sum e_i  OK')
# pair (d0,v1,v2): det = -nu x^5 + ..., x^4 coefficient
P=M.extract([3,0,1],[3,0,1])
dp=sp.Poly(sp.expand(P.det()),x); cp=dp.all_coeffs()
assert dp.degree()==5 and sp.expand(cp[0]+nu)==0
# -det = nu f (x^2 - s x + t): x^4 coeff of -det = -nu(3a+3) - nu*s ... compare
s=sp.expand((-cp[1])/(-nu) - (3*a+3))   # -det = nu x^5 + (-cp1) x^4 ; nu f(x)(x^2 - s x + t) has x^4 coeff nu(-(a+b) - s)
s=sp.expand(-(-cp[1])/nu - (a+b))
assert sp.expand(nu*s-(mu+(a+3)*nu-e[0]-e[1]))==0
print('pair: degree 5, leading -nu, nu(psiL+psiR) = mu + (a+3)nu - e_i - e_j  OK')
# Schur/Jacobi: adj entry (v2,v3) of the 4x4 has degree <= 4 in x, x^4 coefficient = -(nu n23 - b22 b32)
adj=M.adjugate()
q=sp.Poly(sp.expand(adj[1,2]),x)
print('adj(v2,v3) degree',q.degree(),' lead',sp.factor(q.all_coeffs()[0]))
# evaluations at 0, a, b: f = -1 there
for X0,name in ((0,'0'),(a,'a'),(b,'b')):
    fv=sp.expand((x*(x-a)*(x-b)-1).subs(x,X0)); assert fv==-1
print('f(0)=f(a)=f(b)=-1  OK; hence det A = -nu z0, det(A-bN) = nu(b-z0), det(A-aN+a(a+3)J) = nu(a-z0)')
