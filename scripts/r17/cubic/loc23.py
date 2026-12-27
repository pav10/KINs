"""CERTIFIED finite check (Lemma L23): for every odd m (residues of (F_{m-1},F_m) mod 36 repeat with period 24),
there is c1 mod 36, c1 coprime to 6*gcd(v,6)... (c1 odd if v even), such that Z[g] is maximal at 2 and 3,
g root of h(y) = y^3 + (n-c1) y^2 + n y - n, n = v(c1 v - u).  p-maximality of Z[g] depends only on h mod p^2
(Dedekind criterion), hence only on (u, v, c1) mod 36.  Lists, per residue class of m mod 24, the admissible c1 mod 36."""
import cypari2; pari=cypari2.Pari()
F=[0,1]
for i in range(120): F.append(F[-1]+F[-2])
def vp(x,p):
    x=abs(x); k=0
    while x%p==0: x//=p; k+=1
    return k
res={}
for m in range(25,49,2):
    u,v=F[m-1],F[m]
    ok=[]
    for c1 in range(1,37):
        if v%2==0 and c1%2==0: continue
        n=v*(c1*v-u)
        h=pari(f'y^3+({n-c1})*y^2+({n})*y-({n})')
        D=int(pari.poldisc(h)); dK=int(pari.nfdisc([h,[2,3]]))
        if vp(D,2)==vp(dK,2) and vp(D,3)==vp(dK,3): ok.append(c1)
    res[m%24]=ok
    print('m mod 24 =',m%24,'(u,v) mod 36 =',(u%36,v%36),'admissible c1 mod 36:',ok)
assert all(res.values())
print('L23 OK: every odd residue class of m has admissible c1 (also c1 = 1 mod 36 admissible?)', all(1 in r for r in res.values()))
