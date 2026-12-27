import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def analyze(P,top=5):
    S,best,allres=G2(P,KU=0)
    c=S['c']; allres.sort(key=lambda r:-r[0])
    print('P',P,'c',c,'G2',best[0])
    for nl,nu,j,X,hits in allres[:top]:
        al,mu,u=S['edges'][j]
        x1,a,x2=X
        s0=det2(mu,al)
        row=[]
        for i in range(c):
            mi=S['edges'][i][1]
            ai=det2(mi,al)//s0; bi=det2(mi,mu)//s0
            d=(ai+bi*x1)*(ai+bi*x2)-(bi*a)**2
            k=sum(1 for h in hits if h[1]==i)
            row.append((ai,bi,d,k))
        print(' ',nl,'j',j,'X',X,'tr',x1+x2,'det',x1*x2-a*a,[ (r[2],r[3]) for r in row], sorted(hits))
for P in sys.argv[1:]: analyze(eval(P))
