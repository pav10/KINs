import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json
import sympy as sp
from collections import Counter
from rij import Rij
D=_R+'/scripts/r16/thomas/'
x=sp.symbols('x')
for a in map(int,sys.argv[1:]):
    b=2*a+3
    P=json.load(open(D+'pairsx_%d.json'%a))['pairs']
    H=Counter(); emin=10**9
    for r in P:
        d,a1,a1p,b1,a2,a2p,b2,g=r
        mu,nu=d[1],d[2]
        e1=nu*a1[2]-b1[2]**2; e2=nu*a2[2]-b2[2]**2
        emin=min(emin,e1,e2)
        R=Rij(a,r); c=R.all_coeffs()
        H['lead_ok' if c[0]==nu else 'lead_bad']+=1
        H['s_ok' if -c[1]==mu+(a+3)*nu-e1-e2 else 's_bad']+=1
        # R(0) = det of q-Gram
        Mq=sp.Matrix([[mu,b1[1],b2[1]],[b1[1],a1[1],g[1]],[b2[1],g[1],a2[1]]])
        H['t_ok' if c[2]==Mq.det() else 't_bad']+=1
        H['t<=0' if c[2]<=0 else 't>0']+=1
    print(a,dict(H),'min e',emin)
