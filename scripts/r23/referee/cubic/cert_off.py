"""R23/RL certificate (standalone, no sails): off-orbit indecomposable values of the R17 run lattice, m = 5, c1 = 1.
K = Q(g), h(g) = g^3 + 9g^2 + 10g - 10 (n = 10, v = 5, u = 3), psi = 1 - 1/g, zeta = u + v psi, gamma = 1/(zeta(psi-1)),
G = gamma(I + psi X).  For each witness z = x e1 + y e2 (x, y in Z[g]):  Q(z) = gamma(x^2 + 2psi xy + (1+psi)y^2),
|N_{E/Q}(z)| = |N_K(x^2+xy-y^2)| != 1  (so z not in O[lambda]^x e1), and Q(z) indecomposable in O_K: KY-free exhaustive
enumeration of all b in O_K with sum (b_i/beta_i)^2 <= 3 (a superset of the box 0 < b_i < beta_i), exact LLL/Fincke-Pohst
at 3000-bit precision, sign tests at that precision (all elements nonzero algebraic integers of small height)."""
import cypari2
p=cypari2.Pari(); p.allocatemem(4*10**8)
p('h=a^3+9*a^2+10*a-10'); assert p('nfdisc(h)')==p('poldisc(h)')==14360   # Z[g] = O_K
M=lambda e: p.Mod(p(e),p('h'))
g=M('a'); psi=1-1/g; zeta=3+5*psi; gam=1/(zeta*(psi-1))
nf=p('nfinit(h)')
for e in (gam,gam*psi): assert p.denominator(p.nfalgtobasis(nf,p.lift(e)))==1
R=p.polroots(p('h'),precision=3000); emb=lambda x:[p.subst(p.lift(x),'a',r).real() for r in R]
tp=lambda x: all(t>0 for t in emb(x))
assert tp(gam) and all(-0.6180339887<t<1.6180339887 for t in emb(psi))
Z=[M(1),g+3,g*g+7*g+1]   # sails integral basis of this polynomial (a Z-basis of Z[g])
def indec(bt):
    assert abs(int(p.norm(bt)))<=14360
    be=emb(bt); Ze=[emb(z) for z in Z]
    T=p.matrix(3,3,[sum(Ze[i][k]*Ze[j][k]/be[k]**2 for k in range(3)) for i in range(3) for j in range(3)])
    U=p.qflllgram(T); qm=p.qfminim(p.mattranspose(U)*T*U,p('3.0000001'),flag=2)
    for c in range(len(qm[2])):
        w=U*qm[2][c]
        for s in (1,-1):
            b=s*sum(int(p.round(w[i]))*Z[i] for i in range(3))
            if b!=bt and tp(b) and tp(bt-b): return False
    return True
W=[ ((0,0,0),(-1,1,0)), ((-30,13,-2),(12,-3,1)), ((-179,66,-13),(48,-23,3)) ]   # coordinates in (1, g+3, g^2+7g+1)
for xc,yc in W:
    x=sum(c*z for c,z in zip(xc,Z)); y=sum(c*z for c,z in zip(yc,Z))
    Q=gam*(x*x+2*psi*x*y+(1+psi)*y*y); NZ=abs(int(p.norm(x*x+x*y-y*y)))
    print('z =',xc,yc,' Q(z) =',p.lift(Q),' N(Q) =',int(p.norm(Q)),' |N_E/Q(z)| =',NZ,' tp:',tp(Q),' indecomposable:',indec(Q))
# control: run values gamma p_k, k = -1, 0, 1
F={-3:2,-2:-1,-1:1,0:0,1:1,2:1}
for k in (-1,0,1): q=gam*(F[2*k-1]+F[2*k]*psi); print('run k =',k,' N =',int(p.norm(q)),' indecomposable:',tp(q) and indec(q))
