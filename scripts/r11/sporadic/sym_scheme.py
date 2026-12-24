# Symbolic verification (q, A indeterminates; B=(q^2-1)/A) of the scheme identities for n = 2..NMAX.
# K = Q(q,A)[g]/(g^2 - T g + q^2), g = gamma, gc = gamma' = T - g = q^2/g, eta = v1 g^n / q^(2n).
import sys
from sympy import symbols, expand, rem, cancel, together, factor, simplify
q,A,g=symbols('q A g')
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 6
def run(n, Aval=None):
    a = A if Aval is None else Aval
    B=(q**2-1)/a; c0=a*q**(2*n)-B; T=a*a*q**(2*n)-q**2-1
    m=g**2-T*g+q**2
    def R(e):
        e=together(e); nu,de=e.as_numer_denom(); assert not de.has(g)
        return cancel(rem(expand(nu),m,g)/de)
    Z=lambda e: R(e)==0
    gc=T-g; v1=(1+g)/a
    eta=R(v1*g**n)/q**(2*n); etac=R(eta.subs(g,T-g))
    ok=[]
    ok.append(Z(g*gc-q**2)); ok.append(Z(eta*etac-1)); ok.append(Z(eta*gc**n-v1))      # R1, N(eta)=1, R2
    ok.append(Z(a*c0-2-T)); ok.append(Z(v1*(c0-v1)-q**(2*n)))                           # Tr v1=c0, N v1=q^2n
    # sail recurrences
    for j in range(0,n+1): ok.append(Z(g**j+g**(j+1)-a*q**(2*j)*eta*gc**(n-j)))
    for j in range(1,n+1): ok.append(Z(eta*gc**j+eta*gc**(j-1)-a*q**(2*(j-1))*g**(n-j+1)))
    ok.append(Z(g**n+eta*eta*gc**n-c0*eta))
    # non-square certificates: (T+2q)(T-2q)=A^2 disc ; G+G-=disc ; F+F-=disc, F = Tr(v1 gc) +- 2 q^(n+1)
    disc=c0**2-4*q**(2*n)
    ok.append(simplify((T+2*q)*(T-2*q)-a*a*disc)==0)
    trv1gc=R(v1*gc+(v1*gc).subs(g,T-g))
    ok.append(simplify(trv1gc-(a*q**(2*n)+B))==0)
    ok.append(simplify((trv1gc+2*q**(n+1))*(trv1gc-2*q**(n+1))-disc)==0)
    return all(ok), R, eta, etac, gc, T, Z
for n in range(2,NMAX+1):
    ok,_,_,_,_,_,_=run(n); print('n=%d general A: relations+sail+nonsquare identities'%n, ok, flush=True)
    # B = k^2 (k indeterminate), A=(q^2-1)/k^2
    k=symbols('k')
    ok,R,eta,etac,gc,T,Z=run(n,(q**2-1)/k**2)
    key=Z(eta*gc**n+k**2-etac*g**(n+1))
    if n%2==0:
        d=eta
        mul=lambda u,v:(R(u[0]*v[0]-d*u[1]*v[1]),R(u[0]*v[1]+u[1]*v[0]))
        Bf=lambda u,v:R((u[0]*v[0]+d*u[1]*v[1])*gc**n/q**(2*n))     # divide by g^n
        Qf=lambda u:Bf(u,u)
        th=(0,1); z1=(g**n,0); z2=(R(eta*gc**(n//2)),k); w1=mul(th,z1); w2=mul(th,z2)
        vals=[Z(Qf(z1)-g**n),Z(Qf(z2)-g),Z(Qf(w1)-eta*g**n),Z(Qf(w2)-eta*g)]
        pair=[Z(Bf(z1,z2)-eta*gc**(n//2)),Z(Bf(w1,z1)),Z(Bf(w2,z2)),Z(Bf(w1,z2)-k*eta),Z(Bf(w2,z1)+k*eta),Z(Bf(w1,w2)-eta*eta*gc**(n//2))]
        print('   B=k^2: key identity eta g\'^n + B = eta\' g^(n+1):',key,' W1 values',all(vals),' pairings',all(pair))
    else:
        d=R(eta*gc); gg=gc**((n-1)//2)
        mul=lambda u,v:(R(u[0]*v[0]-d*u[1]*v[1]),R(u[0]*v[1]+u[1]*v[0]))
        Bf=lambda u,v:R((u[0]*v[0]+d*u[1]*v[1])*gc**2/q**4)
        Qf=lambda u:Bf(u,u)
        tht=(0,g/q); z1=(g**2,0); z2=(k,gg); w1=mul(tht,z1); w2=mul(tht,z2)
        vals=[Z(Qf(z1)-g**2),Z(Qf(z2)-etac*g**(n-1)),Z(Qf(w1)-eta*g**3),Z(Qf(w2)-g**n)]
        pair=[Z(Bf(z1,z2)-k),Z(Bf(w1,z1)),Z(Bf(w2,z2)),Z(Bf(w1,z2)-gg*eta*q),Z(Bf(w2,z1)+gg*eta*q),Z(Bf(w1,w2)-k*eta*g)]
        print('   B=k^2: key',key,' W2 values',all(vals),' pairings',all(pair))
    # A=1
    ok,R,eta,etac,gc,T,Z=run(n,1)
    if n>=4:
        d=g
        mul=lambda u,v:(R(u[0]*v[0]-d*u[1]*v[1]),R(u[0]*v[1]+u[1]*v[0]))
        Bf=lambda u,v:R((u[0]*v[0]+d*u[1]*v[1])*g**2/q**4)   # divide by gc^2
        Qf=lambda u:Bf(u,u)
        tht=(0,gc/q); z1=(gc**2,0); z2=(-1,1); w1=mul(tht,z1); w2=mul(tht,z2)
        vals=[Z(Qf(z1)-gc**2),Z(Qf(z2)-eta*gc**(n-2)),Z(Qf(w1)-gc**3),Z(Qf(w2)-eta*gc**(n-1))]
        pair=[Z(Bf(z1,z2)+1),Z(Bf(w1,z1)),Z(Bf(w2,z2)),Z(Bf(w1,z2)-q),Z(Bf(w2,z1)+q),Z(Bf(w1,w2)+gc)]
        print('   A=1: W3 values',all(vals),' pairings',all(pair))
