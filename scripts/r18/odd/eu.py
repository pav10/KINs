import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def setup(P):
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; c=S['c']
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    ip=lambda a,b: det2(tau(a),b)
    # A-vertices v_0..v_c
    V=[S['edges'][k][0] for k in range(c)]+[S['alc']]
    return S,tau,ip,V
if __name__=='__main__':
    P=eval(sys.argv[1]); S,tau,ip,V=setup(P); c=S['c']
    print('tau(1)=',tau((1,0)),'eps',S['eps'])
    print('ip(1,1)',ip((1,0),(1,0)),'ip(y,y)',ip((0,1),(0,1)),'ip(1,y)',ip((1,0),(0,1)),ip((0,1),(1,0)))
    print([ip(V[k],V[c-k]) for k in range(c+1)],[ip(V[k],V[c+1-k]) for k in range(1,c+1)])
    print('norms',[ip(v,v) for v in V])
