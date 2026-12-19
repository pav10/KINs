from sympy import *
a,y=symbols('a y')
b=2*a+3
f=expand(y*(y-a)*(y-b)-1)
def vec(h):
    p=Poly(rem(expand(h),f,y),y); return [p.coeff_monomial(1),p.coeff_monomial(y),p.coeff_monomial(y**2)]
w=y*(a-y)**2; uw=(a-y)**2; u=(y-a)*(y-b)
for name,V in (('T2',[1,w,uw]),('T1',[1,u,uw])):
    M=Matrix([vec(v) for v in V]).T
    print(name, 'M=',M, 'det',factor(M.det()))
    Mi=(M.inv()).applyfunc(factor)
    print(' Mi*det =',(Mi*M.det()).applyfunc(factor))
