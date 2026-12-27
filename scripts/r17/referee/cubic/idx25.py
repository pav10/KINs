# Lemma S / V with index: m=25 (v = 5^2*3001), c1 = 1,2,3: J_K = zeta(psi-1) O_K via nfbasis; saturation and H = v/i
import cypari2, math
from fractions import Fraction as Fr
pari=cypari2.Pari()
F=[0,1]
for i in range(60): F.append(F[-1]+F[-2])
m=25; v,u=F[m],F[m-1]
for c1 in (1,2,3,4,6):
    n=v*(c1*v-u)
    h=pari(f'y^3+({n-c1})*y^2+({n})*y-({n})')     # root g ; psi = 1 - 1/g
    nf=pari.nfinit(h); zk=pari.nfbasis(h)
    D=pari.poldisc(h); dK=pari.nfdisc(h); i=int(pari.sqrtint(D//dK))
    g=pari.Mod(pari('y'),h); psi=1-1/g; zeta=u+v*psi
    J=[pari.lift(zeta*(psi-1)*pari.Mod(b,h)) for b in zk]
    # coordinates in basis 1, psi, psi^2 : solve via psi powers
    P=[pari.lift(psi**0*pari.Mod(1,h)),pari.lift(psi),pari.lift(psi**2)]
    Mp=pari.matrix(3,3,[pari.polcoef(P[j],r,'y') for r in range(3) for j in range(3)])
    MJ=pari.matrix(3,3,[pari.polcoef(J[j],r,'y') for r in range(3) for j in range(3)])
    C=pari.matsolve(Mp,MJ)   # columns: J basis in (1,psi,psi^2)
    den=int(pari.denominator(C)); H=pari.mathnf(C*den)/den
    sat = H[0,0]==1 and H[1,1]==1 and pari.denominator(H[0,1])==1
    print(f'c1={c1} index i={i}  saturated={sat}  H={H[2,2]}  v/i={Fr(v,i)}  vp5(n1)={[p for p in (5,) if (c1*v-u)%25==0]}')
