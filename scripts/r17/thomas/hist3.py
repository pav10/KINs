import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json
sys.path.insert(0,_R+'/scripts/r15/thomas')
import domx
from domx import pari
from collections import defaultdict, Counter
D=_R+'/scripts/r16/thomas/'
def run(a):
    Fa=domx.Fld(a); K=Fa.topari
    P=json.load(open(D+'pairsx_%d.json'%a))['pairs']
    byd=defaultdict(list)
    for r in P: byd[tuple(r[0])].append(r)
    H=Counter(); ex=[]
    for d,L in byd.items():
        de=K(d)
        nb=defaultdict(set)
        for r in L:
            x=(tuple(r[1]),tuple(r[2]),tuple(r[3])); y=(tuple(r[4]),tuple(r[5]),tuple(r[6]))
            nb[x].add((y,tuple(r[7])))
        for x,S in nb.items():
            al=K(x[0]); be=K(x[2]); Dx=al*de-be**2
            if Dx==0: H['Dx0']+=1; continue
            co=[]
            for (y,g) in S:
                gy=K(g); by=K(y[2])
                s=(gy*de-be*by)/Dx; t=(al*by-be*gy)/Dx
                co.append((y,g,s,t))
            for i in range(len(co)):
                for j in range(i+1,len(co)):
                    y,g1,s1,t1=co[i]; z,g2,s2,t2=co[j]
                    if s1==s2 or s1==-s2: H['trivial']+=1; continue
                    B=s1*s2*al+(s1*t2+s2*t1)*be+t1*t2*de
                    L_=pari.lift(B)
                    cs=[pari.polcoef(L_,k,'y') for k in range(3)]
                    if any(pari.denominator(c)!=1 for c in cs): H['nonint']+=1; continue
                    c=Fa.frompari(B)
                    fam='A' if d==(0,2*a,2) else 'o'
                    H[(fam,c[0])]+=1
                    e=c[0]
                    ay=K(y[0]); az=K(z[0])
                    w=ay+az-2*e*B   # Q(v_y - e v_z)
                    print('   d',d,'x',x[:2],'y',y[:2],'z',z[:2],'gyz',c,'Q(vy-e vz)',Fa.frompari(w), 'sy/sz', s1/s2)
                    if fam=='o' and abs(c[0])!=1 and len(ex)<10: ex.append((d,x,y,z,c))
    return H,ex
for a in map(int,sys.argv[1:]):
    H,ex=run(a); print('a',a,dict(H)); 
    for e in ex: print('   ',e)
