# symbolic verification over Q(q)[g]/(g^2 - T g + q^2), g = gamma, gc = gamma' = T - g
from sympy import symbols, expand, rem, simplify, Poly, together, cancel, factor
q,g=symbols('q g')
A=q**2-1; c0=A*q**4-1; T=A*A*q**4-q**2-1
D=c0**2-4*q**4
print('D factor:', factor(D)); print('T - (A c0 - 2) =', expand(T-(A*c0-2)))
print('N(gamma)*4 = T^2 - A^2 D =', factor(expand(T**2-A**2*D)))
m=g**2-T*g+q**2
def red(e):
    e=cancel(together(e)); n,d=e.as_numer_denom()
    return cancel(rem(expand(n),m,g)/rem(expand(d),m,g)) if rem(expand(d),m,g).has(g)==False else (rem(expand(n),m,g),rem(expand(d),m,g))
gc=T-g
v1=(1+g)/A
eta=v1/gc**2
# eta as polynomial in g: eta = v1*g^2/q^4
etaP=rem(expand(v1*g**2*q**-4*q**4),m,g)/q**4
def R(e): return simplify(rem(expand(e),m,g))
etaP=R(v1*g**2)/q**4
etac=R(T - 0) # placeholder
print('eta =', etaP)
# conj of eta: replace g->T-g
etac=R(etaP.subs(g,T-g))
print('eta*eta\' =', R(etaP*etac))
v3=R(A*q**2*g - v1); v4=R(A*q**2*v3-g); v5=R(A*v4-v3); v6=R(c0*v5-v4)
print('v3 - eta*gamma\' =',R(v3-etaP*gc)); print('v4 - gamma^2 =',R(v4-g**2)); print('v5 - eta =',R(v5-etaP))
print('v6 - eta*v1 =',R(v6-etaP*v1)); print('c0*1 - v1 - eta\'*gamma^2 =',R(c0-v1-etac*g**2))
print('A*1... gamma = A v1 - 1:',R(A*v1-1-g))
# Gram [[g^2, eta g'],[eta g', g]] det
print('det - eta =', R(g**3-(etaP*gc)**2-etaP))
# vectors: f1,f2 ; e1 = g' f1 - alpha f2, alpha = eta' g^2
al=R(etac*g**2)
def Q(x,y): return R(g**2*x*x+2*etaP*gc*x*y+g*y*y)
print('alpha - conj(v1) =', R(al - v1.subs(g,T-g)))
print('Q(e1) - alpha =', R(Q(gc,-al)-al))
print('Q(-eta\' g f1 + g\' f2) - eta\' g =', R(Q(-etac*g,gc)-etac*g))
print('Bilinear(e1,f2) =', R(gc*etaP*gc - al*g))
