import sys, pickle
from th import *
a=int(sys.argv[1]); K=Field(a); tg=Targets(K); rho=K.rho; f1=pari.deriv(K.pol)
res=pickle.load(open(f'full7_{a}.pkl','rb')); r0=res[0]
s,nd,i,j,g=r0[:5]
G=[[tg.elts[i], pari.Mod(pari(g),K.pol)],[pari.Mod(pari(g),K.pol), tg.elts[j]]]
F0=free_lattice(K,G); cb=[vec_coords(K,v) for v in F0.zb]
ml,_=maximal_overlattices(K,G,cb)
d1=(rho**2-(2*a-1)*rho+a*a-a)/f1   # delta'
for cbm,_ in ml:
    L=lattice_from_cbasis(K,G,cbm); s1,rep=L.sbox(tg)
    rep2=set()
    for x,y in enumerate(tg.elts):
        for d in (d1, d1/rho):     # u=1 targets: d1; u=2: d1/rho
            c=[int(z) for z in K.functional(d)]
            t=int(pari.trace(d*y))
            Tg=L.Tgram(c); V=pari.qfminim(pari.matrix(6,6,[q for rr in Tg for q in rr]),t)[2]
            for k in range(len(V)):
                vv=[int(V[q,k]) for q in range(6)]
                val=tuple(sum(vv[p]*vv[q]*int(L.Bc[p][q][m]) for p in range(6) for q in range(6)) for m in range(3))
                if val==K.icoords(y): rep2.add(x)
    print('s',s1,'first method',sorted(rep),'delta-prime method',sorted(rep2), 'agree', set(rep)==rep2)
