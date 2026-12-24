# D=33 family: A>=2, m=A+1 | q^2-1, c0=A q^2-1, v1^2 - c0 v1 + q^2 = 0, beta = A v1 - 1.
from sympy import symbols, expand, rem, cancel, together, factor, simplify, sqrt, Rational, factorint, isprime
from math import isqrt
A,q,v=symbols('A q v')
m=A+1; c0=A*q**2-1; pol=v**2-c0*v+q**2
def R(e):
    e=together(e); nu,de=e.as_numer_denom(); assert not de.has(v)
    return cancel(rem(expand(nu),pol,v)/de)
conj=lambda e: e.subs(v,c0-v)
beta=A*v-1
print('N(beta)-m =',R(beta*conj(beta)-m))
eta=R(beta**2)/m; print('N(eta) =',R(eta*conj(eta)))
print('beta - eta*beta\' =',R(beta-eta*conj(beta)))
v3=R(eta*conj(v)); c=(A*q**2+1)/(A+1)
print('v1+v3-c*beta =',R(v+v3-c*beta),'; beta+eta-A*v3 =',R(beta+eta-A*v3),'; v3+eta*v1-c0*eta =',R(v3+eta*v-c0*eta))
print('v3*beta - eta - eta*v1 =',R(v3*beta-eta-eta*v), ' (Gram [[v3,b],[b,beta]] has det eta iff b^2 = eta*v1)')
tr=R(v3+conj(v3)); print('Tr(v3)-2q =',factor(tr-2*q),'   Tr(v3)+2q =',factor(tr+2*q))
print('disc =',factor(c0**2-4*q**2))
# numeric: all (A,q) with m | q^2-1 and (A q^2-2q-1)/m a square
print('solutions (A,q,r), q<=3000:')
for qq in range(2,3001):
    for mm in [d for d in range(3,(qq+1)**2+1) if (qq*qq-1)%d==0 and ((qq+1)**2)%d==0] if qq<400 else [3]:
        if (qq*qq-1)%mm or ((qq+1)**2)%mm: continue
        AA=mm-1; num=AA*qq*qq-2*qq-1
        if num%mm==0 and isqrt(num//mm)**2==num//mm and isqrt(mm)**2!=mm:
            print('  A=%d q=%d m=%d r=%d disc=%s'%(AA,qq,mm,isqrt(num//mm),factorint((AA*qq*qq-1)**2-4*qq*qq)))
