"""Independent certificate for a model witness (X1, d, C): build the Gram matrix of v1, v2, w1 (,w2) over O
   G = [[A, c^T],[c, c A^-1 c^T]],  A = I + mu X1,  c = rows of C with G0-weight 1 (B(v_i, w_j) = (G0 C)_{j i}/(G0)_jj ... )
   and check exactly: entries in O, A totally positive definite, diagonal values are indecomposables
   on the edges, and count square classes."""
import sys, json; sys.path.insert(0,'.'); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from model2 import field
from rqf import QF, same_square_class
def certify(D, X, d, C):
    f=field(D); mu=f['mu']; u=f['u']; one=QF(D,1,0); zero=QF(D,0,0)
    A=[[one+X[0][0]*mu, X[0][1]*mu],[X[1][0]*mu, one+X[1][1]*mu]]
    detA=A[0][0]*A[1][1]-A[0][1]*A[0][1]
    assert detA.is_tot_pos() and A[0][0].is_tot_pos()
    Ai=[[A[1][1]/detA, -A[0][1]/detA],[-A[1][0]/detA, A[0][0]/detA]]
    rows=[C[0]] + ([C[1]] if d==1 else [])
    vals=[A[0][0],A[1][1]]
    for r in rows:
        c=[one*r[0], one*r[1]]
        q=sum((c[i]*Ai[i][j]*c[j] for i in range(2) for j in range(2)), zero)
        assert q.is_integral() and q.is_tot_pos()
        # q must lie on the edge eps^-1 E1 = sigma(E1): q = 1 + w mu' with 0<w<u
        w=None
        for z in range(1,u):
            if q==one+z*mu.conj(): w=z
        assert w is not None, q
        vals.append(q)
    if d==1:   # cross term between w1, w2 must be integral too
        c1=[one*C[0][0],one*C[0][1]]; c2=[one*C[1][0],one*C[1][1]]
        q12=sum((c1[i]*Ai[i][j]*c2[j] for i in range(2) for j in range(2)), zero)
        assert q12.is_integral()
    cls=[]
    for v in vals:
        if not any(same_square_class(v,x) for x in cls): cls.append(v)
    return len(cls)
if __name__=='__main__':
    n=0
    for fn in sys.argv[1:]:
        for l in open(fn):
            r=json.loads(l)
            if r['S_model']>=3:
                w=r['wit']; nc=certify(r['D'],w['X'],w['d'],w['C'])
                assert nc==r['S_model'],(r,nc); n+=1
    print('certified',n)
