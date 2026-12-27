import os as _os
"""Unimodular overlattices of frame lattices M_X when J = m^2 (det G_X = J*eps)."""
import sys, os
sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals, yfield, run_data, QF, sqfree, F
from math import isqrt
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'src')
from lattice import exact_sq_classes

def runP(U,a,r): return [U]+[a]*(2*r+1)+[U]

def Xs(a):
    out=[]
    for i in range(1,a):
        m2=1+i*(a-i); m=isqrt(m2)
        if m*m==m2: out.append((i,m))
    return out

def members(U,a,r,kmax=4000, need_sq=True):
    P=runP(U,a,r); h,g,h2,t0=tvals(P); c1=U*U-a*U-1
    for k in range(kmax):
        t=t0+k*h
        if t<=U or t%2==0: continue
        Jn=c1*t+2*U-a; assert Jn%h==0; J=Jn//h
        mm=isqrt(J)
        if need_sq and (mm*mm!=J or mm<2): continue
        yield P,t,J,mm

def theta(D): return QF(D,F(1,2),F(1,2)) if D%4==1 else QF(D,0,1)

def tocoords(x,D):
    # x = c0 + c1*theta
    th=theta(D)
    c1=x.b/th.b; c0=x.a-c1*th.a
    return c0,c1

def overlattice(G,m,D):
    """Z-basis (as K^2 vectors) of M = O^2 + O w/m, w = (-G12, G11)."""
    th=theta(D); one=QF(D,1,0); z=QF(D,0,0)
    w=(QF(D,0,0)-G[0][1], G[0][0])
    gens=[(one,z),(z,one),(th,z),(z,th),(w[0]*F(1,m),w[1]*F(1,m)),(w[0]*th*F(1,m),w[1]*th*F(1,m))]
    rows=[]
    for v in gens:
        a0,a1=tocoords(v[0],D); b0,b1=tocoords(v[1],D)
        rows.append([a0,b0,a1,b1])
    den=1
    from math import lcm
    for r_ in rows:
        for x in r_: den=lcm(den,F(x).denominator)
    Mz=Matrix([[int(F(x)*den) for x in r_] for r_ in rows]).T  # columns = generators
    H=hermite_normal_form(Mz)   # columns span same lattice
    basis=[]
    for j in range(H.shape[1]):
        col=[F(int(H[i,j]),den) for i in range(4)]
        basis.append((QF(D,col[0],0)+QF(D,col[2],0)*th, QF(D,col[1],0)+QF(D,col[3],0)*th))
    assert len(basis)==4
    return basis,w

def Bform(G,u,v):
    return G[0][0]*u[0]*v[0]+G[0][1]*(u[0]*v[1]+u[1]*v[0])+G[1][1]*u[1]*v[1]

def analyse(U,a,r,i,mX,t,m, classes=True):
    P=runP(U,a,r); d=run_data(P,t); D=d['D']
    al,mu=d['al'],d['mu']
    G=[[al(1)+mu(1)*i, mu(1)*mX],[mu(1)*mX, al(1)+mu(1)*(a-i)]]
    det=G[0][0]*G[1][1]-G[0][1]*G[1][0]
    eps=d['eps']; J=m*m
    res=dict(U=U,a=a,r=r,i=i,t=t,m=m,D=D,s=2*r+4,det_is_Jeps=(det==eps*J))
    basis,w=overlattice(G,m,D)
    # classical check
    ok=all(Bform(G,u,v).is_integral() for u in basis for v in basis)
    res['classical']=ok
    # det of Z-basis trace form vs O-lattice: compute volume via B-matrix of Z-basis Tr(B)
    if classes and ok:
        cl,pe=exact_sq_classes(D,G,basis)
        res['classes']=len(cl); res['per_edge']=pe
    res['sqfree']=sqfree(D)
    return res

if __name__=='__main__':
    U,a,r=map(int,sys.argv[1:4]); nmax=int(sys.argv[4]) if len(sys.argv)>4 else 3
    cnt=0
    for P,t,J,m in members(U,a,r,kmax=200000):
        _,_,n0=yfield(P,t)
        D=t*t+4*n0
        if not sqfree(D): print('nonsqf',t,J); continue
        for (i,mX) in Xs(a):
            print(analyse(U,a,r,i,mX,t,m),flush=True)
            break
        cnt+=1
        if cnt>=nmax: break
