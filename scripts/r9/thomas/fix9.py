import th
from th import *
a=9; K=Field(a); tg=Targets(K)
orig=th.glue_candidates
th.glue_candidates=lambda K,L,cb,pmax_enum=200000: orig(K,L,cb,pmax_enum=300000)
for (i,j,g) in [(172,177,'18*y^2 - 378*y + 2'),(64,69,'2*y^2 - 42*y')]:
    gg=pari.Mod(pari(g),K.pol); G=[[tg.elts[i],gg],[gg,tg.elts[j]]]
    F0=free_lattice(K,G); cb=[vec_coords(K,v) for v in F0.zb]
    ml,ns=th.maximal_overlattices(K,G,cb,limit=5000)
    print(i,j,'lattices seen',ns,'maximal',len(ml),'skips',[sk for _,sk in ml if sk],'s',[lattice_from_cbasis(K,G,c).sbox(tg)[0] for c,_ in ml], flush=True)
