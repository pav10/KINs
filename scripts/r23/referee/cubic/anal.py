# structure of off-orbit witnesses: content ideal (x,y), relative norm nu = x^2+xy-y^2 and its factorisation; Y_M
import sys, math
exec(open('allrep.py').read().split("# ---- independent")[0].replace("print(","(lambda *a,**k:None)("))
bnf=pari('BNF=bnfinit(h,1)')
detG=gam*gam*(1+psi-psi*psi)
NdG=abs(pari.norm(detG)); d=int(rec['disc'])
print('d',d,'N(det G)',NdG,' Y_M = d*5^1.5/sqrt N(detG) =',float(d*5**1.5/math.sqrt(float(NdG))))
seen=set()
for b,c,nz in res:
    if nz==1 or b in seen: continue
    seen.add(b)
    x=sum(c[i]*zb[i] for i in range(3)); y=sum(c[3+i]*zb[i] for i in range(3))
    I=pari.idealadd(bnf,pari.lift(x),pari.lift(y)); NI=pari.idealnorm(bnf,I)
    nu=x*x+x*y-y*y
    fa=pari.idealfactor(bnf,pari.lift(nu))
    pr=[(int(pari.idealnorm(bnf,fa[0][i])),int(fa[1][i])) for i in range(len(fa[0]))]
    print(f'value {b}: |N z|={nz}  N(content (x,y))={NI}  nu-factorisation (N P, e): {pr}')
