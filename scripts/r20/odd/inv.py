from sympy import symbols, Matrix, Rational, simplify, expand, factor
b,c,V,w,k=symbols('b c V w k')
a=b*c**2
Mx=lambda x: Matrix([[x,1],[1,0]])
Q=Matrix([[-c**2,a/2],[a/2,1]])
N=Mx(b)*Q*Mx(b).T
T=Mx(a)*Mx(b)
print('invariance (Ma Mb)^T? test1:', simplify(T*N*T.T-N))
print('test2:', simplify(T.T*N*T-N))
N2=Mx(b).T*Q*Mx(b)
print('test3:', simplify(T.T*N2*T-N2), simplify(T*N2*T.T-N2))
# general identity: disc of F restricted to line
x0,z0,g,h=symbols('x0 z0 g h')
F=lambda x,z: x**2+a*x*z-c**2*z**2
Fk=expand(F(x0+k*g,z0+k*h)); A=Fk.coeff(k,2);B=Fk.coeff(k,1);C=Fk.coeff(k,0)
print('disc identity:', factor(expand(B*B-4*A*C)))
