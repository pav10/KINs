"""Seeds: z1 with Q = e_i (cone-0 edge chain), z2 with Q = u*e_j = rho^-1 e_j (cone-1 edge chain), all gamma (th.gammas); maximal overlattices; count targets."""
import sys, time
import th
from th import pari
from vecs import cone_vectors
from scan_ec import classes
def run(a, verbose=3):
    K=th.Field(a); rho=K.rho; theta=rho*(rho-a); u=1/rho; out=[]; nl=0
    for i in range(1,a+4):
        for j in range(1,a+4):
            x1=1+i*theta; x2=u*(1+j*theta)
            for g in th.gammas(K,x1,x2):
                for sg in ((1,) if g==0 else (1,-1)):
                    gg=sg*g; G=[[x1,gg],[gg,x2]]; d=x1*x2-gg*gg; nd=int(pari.norm(d))
                    F0=th.free_lattice(K,G); lats=[F0]
                    if not all(e<2 for e in pari.factor(nd)[1]):
                        cb=[th.vec_coords(K,v) for v in F0.zb]
                        ml,ns=th.maximal_overlattices(K,G,cb,limit=3000)
                        lats=[th.lattice_from_cbasis(K,G,cbm) for cbm,sk in ml]
                    for L in lats:
                        nl+=1
                        o0,_=cone_vectors(K,L,0); o1,_=cone_vectors(K,L,1)
                        t0={(0,m,n) for m,n,_ in o0}; t1={(1,m,n) for m,n,_ in o1}
                        out.append((len(t0)+len(t1),max(len(t0),len(t1)),len(o0),len(o1),i,j,str(pari.lift(gg)),nd,sorted(t0),sorted(t1)))
    out.sort(reverse=True)
    print('a',a,'lattices',nl,'max total targets',out[0][0],'max per cone',max(r[1] for r in out),flush=True)
    for r in out[:verbose]: print('   ',r[:8],r[8],r[9],'classes',classes(K,r[8]+r[9]),flush=True)
if __name__=='__main__':
    for a in map(int,sys.argv[1:]):
        t0=time.time(); run(a); print('  time',round(time.time()-t0,1),flush=True)
