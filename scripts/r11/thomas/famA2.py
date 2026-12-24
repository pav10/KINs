from itertools import combinations
import cypari2; pari=cypari2.Pari()
src=open('famA.py').read().split("found=None")[0]
exec(src)
def evalmod(n_,g0,l):
    s=0
    for (e,),c in n_.terms():
        c=Rational(c); s+=int(c.p)*pow(int(c.q),-1,l)*pow(g0,e,l)
    return s%l
pats={}
for l in [q for q in range(7,60) if all(q%d for d in range(2,int(q**.5)+1))]:
    for g0 in range(l):
        vs=[evalmod(n_,g0,l) for n_ in N]
        if 0 in vs: continue
        pats[(l,g0)]=tuple(leg(v,l) for v in vs)
sol=None; keys=sorted(pats)
for k1 in keys:
    for k2 in keys:
        if k1[0]<k2[0] and all(pats[k1][i]!=pats[k1][j] or pats[k2][i]!=pats[k2][j] for i,j in combinations(range(4),2)):
            sol=(k1,pats[k1],k2,pats[k2]); break
    if sol: break
print('witness:',sol)
(l1,g1),_,(l2,g2),_=sol
mem=[]
for gv in range(3,3000):
    if gv%10 in (3,7) and gv%l1==g1 and gv%l2==g2:
        av=(gv*gv+26)//5; ff=pari(f"x^3-{3*av+3}*x^2+{av*(2*av+3)}*x-1")
        mem.append((gv,av,bool(pari.poldisc(ff)==pari.nfdisc(ff))))
print('modulus',10*l1*l2,'members (g,a,good):',mem)
