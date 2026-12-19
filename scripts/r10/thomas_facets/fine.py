from sympy import *
a,y,j,k=symbols('a y j k')
b=2*a+3; f=expand(y*(y-a)*(y-b)-1)
def vec(h):
    p=Poly(rem(expand(h),f,y),y); return [p.coeff_monomial(m) for m in (1,y,y**2)]
th=y*(y-a); P=(a-y)**2; ej=1+j*th; ej1=1+(j+1)*th
M=Matrix([vec(P),vec(ej),vec(ej1)]).T
print('det',factor(M.det()))
Mi=M.inv().applyfunc(factor)
for e in ([1,0,0],[0,1,0],[0,0,1]): print(list((Mi*Matrix(e)).applyfunc(factor)))
# candidate: x_k = (k*P + ... )? test lattice point x = (k/a)*P + (1 - ...)...
