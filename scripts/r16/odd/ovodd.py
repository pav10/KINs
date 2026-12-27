import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Unimodular overlattice of the t-flanked frame lattice M_S (odd period), when (det G_S) is an ideal square.
M = M_S + b^{-1} w, b^2 = (det G_S), w = (-G12, G11) (G11 prime to b).  Certificate: repo exact_sq_classes."""
import sys, json
sys.set_int_max_str_digits(0)
sys.path.insert(0,_R+'/scripts/r15/odd_c'); sys.path.insert(0,_R+'/scripts/r13/runs')
from olib import *            # QF, F, matP(lib), yfield, betas, frame_gram, det2, exact_sq_classes, sqfree
from flist import cf_period
from math import isqrt, gcd
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)

def build(P, t, a, b, c, i, r):
    bc=b*c; m=isqrt(1+i*(bc-i)); assert m*m==1+i*(bc-i)
    X=[[c*i,c*m],[c*m,c*(bc-i)]]
    D,y,n0,beta=sail(P,t); n=len(P); cidx=n//2; j0=cidx-r
    G=frame_gram(beta,j0,X); d=det2(G)
    return D,G,d,X,j0

def co(g, D):   # g = c0 + c1*th, th = (1+sqrt D)/2
    c1=2*g.b; c0=g.a-c1*F(1,2); return [c0,c1]

STRICT=True
def overlattice(D, G, d):
    q=lambda k: QF(D,k,0); th=QF(D,F(1,2),F(1,2))
    nf=pari(f'nfinit(x^2-x-{(D-1)//4})')
    assert str(pari.nfbasis(pari(f'x^2-x-{(D-1)//4}')))=='[1, x]'
    c0,c1=co(d,D); de=pari(f'{c0}+{c1}*x')
    fa=pari.idealfactor(nf,de)
    np_=int(pari.matsize(fa)[0])
    bb=pari(1)
    for k in range(np_):
        pr=fa[0][k]; e=int(fa[1][k])
        if e%2 and STRICT: return None, 'not an ideal square'
        if e//2: bb=pari.idealmul(nf,bb,pari.idealpow(nf,pr,e//2))
    Nb=int(pari.idealnorm(nf,bb))
    binv=pari.idealinv(nf,bb)        # HNF matrix, columns = Z-basis in zk=[1,x]
    cols=[[F(str(binv[jj][ii])) for ii in range(2)] for jj in range(2)]   # binv[col][row]
    # choose v = e1 + lam e2 with Q(v) prime to b
    for lam in range(0,50):
        v=(q(1),q(lam))
        Qv=G[0][0]+q(2*lam)*G[0][1]+q(lam*lam)*G[1][1]
        cq=co(Qv,D)
        if gcd(int(pari.idealnorm(nf,pari.idealadd(nf,bb,pari(f'{cq[0]}+{cq[1]}*x')))),Nb)==1: break
    else: return None,'no coprime vector'
    # w with B(w, v) = 0: w = J G v , J=[[0,-1],[1,0]] -> w = (-(Gv)_2, (Gv)_1)
    Gv=(G[0][0]+q(lam)*G[0][1], G[1][0]+q(lam)*G[1][1])
    w=(-Gv[1], Gv[0])
    gens=[[q(1),q(0)],[q(0),q(1)],[th,q(0)],[q(0),th]]
    for col in cols:
        el=q(col[0])+th*col[1]
        gens.append([el*w[0], el*w[1]])
    vec=lambda g: co(g[0],D)+co(g[1],D)
    A=[vec(g) for g in gens]
    den=1
    for row in A:
        for x in row: den=den*x.denominator//gcd(den,x.denominator)
    B=Matrix([[int(x*den) for x in row] for row in A])
    H=hermite_normal_form(B.T).T
    rows=[list(H.row(k)) for k in range(H.rows) if any(H.row(k))]
    assert len(rows)==4
    basis=[(q(F(rr[0],den))+th*F(rr[1],den), q(F(rr[2],den))+th*F(rr[3],den)) for rr in rows]
    # index [M:M_S] = |det of basis coords|^{-1}
    Mb=Matrix([[F(rr[k],den) for k in range(4)] for rr in rows])
    index=1/abs(Mb.det())
    def Bf(u,v): return u[0]*G[0][0]*v[0]+u[0]*G[0][1]*v[1]+u[1]*G[1][0]*v[0]+u[1]*G[1][1]*v[1]
    integ=all(all(z.denominator==1 for z in co(Bf(basis[x],basis[yy]),D)) for x in range(4) for yy in range(4))
    return dict(basis=basis,index=index,Nb=Nb,classical=integ,lam=lam), 'ok'

def certify(P,t,a,b,c,i,r):
    D,G,d,X,j0=build(P,t,a,b,c,i,r)
    rec=dict(P=P,t=t,a=a,b=b,c=c,i=i,r=r,D=str(D),s=len(P)+1)
    cf=cf_period(D); rec['period_ok']= (cf==[t]+P or cf==[ (t-1)//2 ]+P)  # omega vs y convention
    rec['cf_head']=cf[:3]; rec['s_cf']=len(cf)
    rec['sqfree']=bool(sqfree(D))
    N=d.norm(); rec['Ndet_square']= (N>0 and isqrt(int(N))**2==int(N))
    if not (rec['sqfree'] and rec['Ndet_square']): return rec
    ov,msg=overlattice(D,G,d); rec['ov']=msg
    if ov is None: return rec
    rec['index']=str(ov['index']); rec['Nb']=ov['Nb']; rec['classical']=ov['classical']
    rec['unimodular']= (ov['index']==isqrt(int(N)))
    cl0,pe0=exact_sq_classes(D,G,basisK(D)); rec['classes_MS']=len(cl0)
    cl,pe=exact_sq_classes(D,G,ov['basis'])
    rec['classes']=len(cl); rec['per_edge']=pe
    return rec, (D,G,ov['basis'])

if __name__=='__main__':
    for l in open(sys.argv[1]):
        z=json.loads(l)
        a,b,c,r=z['a'],z['b'],z['c'],z['r']
        bc=b*c; ii=[i for i in range(1,bc) if isqrt(1+i*(bc-i))**2==1+i*(bc-i)]
        for i in ii[:1]:
            out=certify(z['P'],z['t'],a,b,c,i,r)
            rec=out[0] if isinstance(out,tuple) else out
            print(json.dumps(rec),flush=True)
