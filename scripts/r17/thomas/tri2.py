import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# triangle search on exact pair data, allowing repeated domino data (C66 gap)
import sys, json
sys.path.insert(0,_R+'/scripts/r15/thomas')
import domx
from domx import pari
from collections import defaultdict
import os; D=os.environ.get('PXDIR',_R+'/scripts/r16/thomas/')
def run(a):
    Fa=domx.Fld(a); K=Fa.topari
    P=json.load(open(D+'pairsx_%d.json'%a))['pairs']
    byd=defaultdict(list)
    for r in P: byd[tuple(r[0])].append(r)
    res=[]
    for d,L in byd.items():
        de=K(d)
        nb=defaultdict(set)
        for r in L:
            x=(tuple(r[1]),tuple(r[2]),tuple(r[3])); y=(tuple(r[4]),tuple(r[5]),tuple(r[6]))
            nb[x].add((y,tuple(r[7])))
        for x,S in nb.items():
            al=K(x[0]); be=K(x[2]); Dx=al*de-be**2
            S=list(S)
            # coordinates: v_y = s*v_x + t*d, B(v_y,v_x)=g, B(v_y,d)=be_y
            co=[]
            for (y,g) in S:
                gy=K(g); by=K(y[2])
                if Dx==0: continue
                s=(gy*de-be*by)/Dx; t=(al*by-be*gy)/Dx
                co.append((y,g,s,t))
            for i in range(len(co)):
                for j in range(i+1,len(co)):
                    y,g1,s1,t1=co[i]; z,g2,s2,t2=co[j]
                    B=s1*s2*al+(s1*t2+s2*t1)*be+t1*t2*de
                    L_=pari.lift(B)
                    cs=[pari.polcoef(L_,k,'y') for k in range(3)]
                    if any(pari.denominator(c)!=1 for c in cs): continue
                    c=Fa.frompari(B)
                    if c[0]==0:
                        res.append((d,x,y,z,g1,g2,c))
    return res
for a in map(int,sys.argv[1:]):
    r=run(a); print('a',a,'triangles',len(r))
    for t in r[:20]: print('  ',t)
