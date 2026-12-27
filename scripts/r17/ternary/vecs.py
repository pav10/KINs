from ovl import *
from lattice import edge_deltas
def frame_vectors(D,G,basis=None):
    r=len(G)
    if basis is None: basis=free_basis(D,r)
    n=len(basis); out=[]
    Bm=[[bform(G,basis[a],basis[b]) for b in range(n)] for a in range(n)]
    for dl in edge_deltas(D):
        T=[[int((dl*Bm[a][b]).trace()) for b in range(n)] for a in range(n)]
        Tr,U=lll_gram(T); vs=[]
        for nv,wv in enum_short(Tr,1):
            if nv!=1: continue
            v=[sum(wv[i]*U[i][j] for i in range(n)) for j in range(n)]
            vec=[QF(D,0,0)]*r
            for a in range(n):
                if v[a]: vec=[vec[k]+basis[a][k]*v[a] for k in range(r)]
            vs.append((vec,bform(G,vec,vec)))
        out.append((dl,vs))
    return out
if __name__=="__main__":
    import sys
    from edgemodel import field
    n=int(sys.argv[1]); v=list(map(int,sys.argv[2:5])); D=n*n+2
    fd=field(D); e=fd['edges'][0]; al,mu=e['al'],e['mu']; Z=QF(D,0,0)
    G=[[(al if i==j else Z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
    for dl,vs in frame_vectors(D,G):
        print('delta',dl)
        for vec,val in vs: print('  ',vec,val)
    print(fd['eps'])
