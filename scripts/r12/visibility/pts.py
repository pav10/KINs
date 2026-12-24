"""For each field: lattices with many 2-value edges; per 2-value edge E': Q, c = N(f_E'), d_E' (balanced mod eps^4), visibility."""
import sys,json,math
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r11", "edges"))
from edgemodel import *
from indec import normalize_unit
def evaluate2(fld, e, T, Mmu):
    TM = mm(T, Mmu); al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']
    def Bf(x,y):
        y0 = sum(x[i]*T[i][j]*y[j] for i in range(4) for j in range(4))
        m1 = sum(x[i]*TM[i][j]*y[j] for i in range(4) for j in range(4))
        return y0*al + F(m1 - y0*t1, t2)*mu
    out=[]
    for e2 in fld['edges']:
        lam = e2['dlt']/e['dlt']
        a, b = coords(lam, QF(al.D,1,0), fld['th'])
        Tp = [[int(a*T[i][j]+b*TM[i][j]) for j in range(4)] for i in range(4)]
        sv = norm1(Tp)
        out.append([(x, Bf(x,x)) for x in sv])
    return out, Bf
def analyse(D, thresh=None, show=3):
    fld=field(D); reps,sig=edge_orbits(fld); res=[]
    for ei in reps:
        e=fld['edges'][ei]
        for X,C,G0,T,Mmu,c in lattices(e):
            ev,Bf=evaluate2(fld,e,T,Mmu)
            two=[]
            for j,vs in enumerate(ev):
                vals=set(str(v) for _,v in vs)
                if len(vals)>=2:
                    # all pairs with distinct values
                    for a in range(len(vs)):
                        for b in range(a+1,len(vs)):
                            if vs[a][1]!=vs[b][1]:
                                bb=Bf(vs[a][0],vs[b][0]); d=vs[a][1]*vs[b][1]-bb*bb
                                two.append((j,d))
            n=detG(G0)
            res.append((len(set(j for j,_ in two)),n,two,[len(v) for v in ev]))
    res.sort(key=lambda r:-r[0])
    return fld,res
if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        fld,res=analyse(D)
        Delta=D if D%4==1 else 4*D
        print('D',D,'s',fld['s'],'Q',[e['Q'] for e in fld['edges']],'u',[e['u'] for e in fld['edges']])
        seen=set()
        for m2,n,two,ks in res[:40]:
            key=(m2,n,tuple(ks))
            if key in seen or m2<res[0][0]: continue
            seen.add(key)
            print('  m2',m2,'n',n,'k',ks)
            for j,d in two:
                Nd=d.norm(); c2=Nd/n; c=math.isqrt(int(c2)); assert c*c==c2
                dl=fld['edges'][j]['dlt']; A=dl*dl*d
                vis=1-(float(A.trace())+2*math.sqrt(float(A.norm())))
                print('     edge',j,'Q',fld['edges'][j]['Q'],'c',c,'d',d,'slack %.3f'%vis, 'c*Q*sqrt(n)*4/Delta %.3f'%(4*c*fld['edges'][j]['Q']*math.sqrt(n)/Delta))
