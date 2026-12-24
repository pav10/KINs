# independent symbolic check of F1-F5 (own implementation: companion-matrix arithmetic)
import sympy as sp
a,lam,c,m,n,mu,nu,j=sp.symbols('a lam c m n mu nu j')
b=2*a+3
# companion matrix of rho on basis (1,y,y^2): y^3=(a+b)y^2-ab y+1
R=sp.Matrix([[0,0,1],[1,0,-a*b],[0,1,a+b]])  # columns = images of 1,y,y^2
I=sp.eye(3)
PHI=a*I-R; TH=R*(R-a*I); U=(R-a*I)*(R-b*I)
assert sp.simplify(R*U-I)==sp.zeros(3)
# change of basis: columns of C = (1,phi,theta) in (1,y,y^2)
C=sp.Matrix([[1,a,0],[0,-1,-a],[0,0,1]])
Ci=C.inv()
def M_in_new(X): return sp.simplify(Ci*X*C)
x=sp.Matrix([c,m,n])
def show(name,X,expect):
    got=(M_in_new(X)*x).applyfunc(sp.expand)
    ok=all(sp.expand(got[i]-expect[i])==0 for i in range(3))
    print(name,list(got),'OK' if ok else 'MISMATCH expected %s'%(expect,))
show('rho*',R,[a*c+n,-c,b*n-m])
show('u*',U,[-m,b*c+a*b*m-n,c+a*m])
show('phi*',PHI,[-n,c+a*m,m-(a+3)*n])
e=lambda v: C*sp.Matrix(v)   # to y-basis
def elt(v): 
    w=C*sp.Matrix(v); return w[0]*I+w[1]*R+w[2]*R*R
def coords(X): return list((Ci*X[:,0]).applyfunc(sp.expand))
print('phi^2',coords(PHI*PHI),' (1-phi)^2',coords((I-PHI)**2),' (1+phi)^2',coords((I+PHI)**2),' rho phi',coords(R*PHI),' theta',coords(TH))
print('u e_j',coords(U*(I+j*TH)),' rho phi^2',coords(R*PHI*PHI), 'rho^2*(0,a+1,1)',coords(R*R*elt([0,a+1,1])), 'rho*(0,a+1,1)',coords(R*elt([0,a+1,1])))
print('N(phi)=',sp.factor(PHI.det()),' N(1-phi)=',sp.factor((I-PHI).det()))
B=[I,PHI,TH]
def gram(l):
    return sp.Matrix(3,3,lambda i,k: sp.expand(sum(l[t]*coords(B[i]*B[k])[t] for t in range(3))))
s=sp.symbols('s')
for l in [(1,1,0),(a,1,0),(1,a-1,0),(a*b-1,1,0),(a-1,0,1)]:
    G=gram(l); mins=[sp.expand(G[:k,:k].det()) for k in (1,2,3)]
    sh=[sp.Poly(sp.expand(mm.subs(a,3+s)),s).all_coeffs() for mm in mins]
    print(l,mins,sh, all(all(cc>=0 for cc in cs) and cs[-1]>0 for cs in sh))
G=gram((1,lam,0)); print('Gram(1,lam,0)',G.tolist(),[sp.factor(G[:k,:k].det()) for k in (1,2,3)])
y=sp.symbols('y'); f=y*(y-a)*(y-b)-1
print('det - f(lam) =',sp.expand(G.det()-f.subs(y,lam)),'  det+f:',sp.expand(G.det()+f.subs(y,lam)))
print('q-gram',gram((0,1,0)).tolist(),gram((0,1,0)).det())
print('f(1/(ab-1))*(ab-1)^3 =',sp.factor(sp.expand(f.subs(y,1/(a*b-1))*(a*b-1)**3)))
print('f(a-1/a^2)*a^6=',sp.factor(sp.expand(f.subs(y,a-1/a**2)*a**6)))
# trace form check: is T=(a,1,0) equal to Tr(delta2 .) with delta2=(a rho-1)(rho-b)/f'(rho)?
fp=3*R*R-2*(a+b)*R+a*b*I
d2=(a*R-I)*(R-b*I)*fp.inv()
print('Tr(delta2*(1,phi,theta)) =',[sp.simplify((d2*X).trace()) for X in B])
