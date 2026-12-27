from hinge import *
from mpmath import mp, mpf, sqrt as msqrt, floor, ceil
mp.dps=80
def emb(x):
    D=x.D; r=msqrt(mpf(D))
    return (mpf(x.a.numerator)/x.a.denominator + mpf(x.b.numerator)/x.b.denominator*r,
            mpf(x.a.numerator)/x.a.denominator - mpf(x.b.numerator)/x.b.denominator*r)
def box_points(D, lo1, hi1, lo2, hi2):
    """elements z of O with lo1<z1<hi1, lo2<z2<hi2"""
    w=omega(D); w1,w2=emb(w); out=[]
    # z = x + y w ; z1 - z2 = y (w1-w2)
    ymin=int(floor((lo1-hi2)/(w1-w2)))-1; ymax=int(ceil((hi1-lo2)/(w1-w2)))+1
    if ymax-ymin>10**6: raise ValueError("box too big %d"%(ymax-ymin))
    for y in range(ymin,ymax+1):
        xmin=max(lo1-y*w1, lo2-y*w2); xmax=min(hi1-y*w1, hi2-y*w2)
        for x in range(int(ceil(xmin)), int(floor(xmax))+1):
            out.append(QF(D,x,0)+w*y)
    return out
def ext_basis(D,h):
    """h = (x,y) in O^2 primitive; return g with det[h,g]=1 (or None)."""
    x,y=h
    # find u,v in O with x*v - y*u = 1 : search via Z-basis linear algebra
    from sympy import Matrix
    w=omega(D)
    # unknowns u=u0+u1 w, v=v0+v1 w; equation x*v - y*u = 1 in Z-basis
    cols=[]
    for c in (lambda: (QF(D,0,0)-y, QF(D,0,0)), ):
        pass
    vecs=[ (QF(D,0,0)-y, ), (QF(D,0,0)-y*w,), (x,), (x*w,) ]
    def co(z):
        b=z.b/w.b; a=z.a-b*w.a; return (a,b)
    M=Matrix([[F(c) for c in co(v[0])] for v in vecs]).T   # 2x4 integer?
    from sympy.matrices.normalforms import smith_normal_form
    # brute force small search
    import itertools
    rng=range(-60,61)
    return None
def gram3(A,b1,c1,b2,c2,gam):
    return [[A,b1,b2],[b1,c1,gam],[b2,gam,c2]]
