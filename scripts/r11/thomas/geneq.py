from sympy import *
a,y,m,n,r,q,s,Q,R=symbols('a y m n r q s Q R')   # beta=1+q phi+s theta ; beta''=Q phi+R theta
b=2*a+3; f=expand(y*(y-a)*(y-b)-1); phi=a-y; theta=y*(y-a)
def cmn(h):
    p=Poly(rem(expand(h),f,y),y); c0,c1,c2=[p.coeff_monomial(t) for t in (1,y,y**2)]
    return [expand(c0+(c1+a*c2)*a), expand(-(c1+a*c2)), expand(c2)]
E=cmn((1+m*phi+n*theta)*(2+r*theta)-(1+q*phi+s*theta)**2-y*(Q*phi+R*theta)**2)
for nm,e in zip('c phi theta'.split(),E): print(nm,':',collect(e,[Q,R,q,s]))
# combination: theta - (a+3)*c
print('theta-(a+3)c:',expand(E[2]-(a+3)*E[0]))
print('c + b*phi :',expand(E[0]+b*E[1]))
