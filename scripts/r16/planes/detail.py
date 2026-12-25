import sys
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('planes.py').read().split("def main")[0])
D=int(sys.argv[1]); ei=int(sys.argv[2]); Xw=eval(sys.argv[3]); Cw=eval(sys.argv[4])
fld=field(D); e=fld['edges'][ei]
for X,C,G0,T,Mmu,c in lattices(e):
    if X!=Xw or C!=Cw: continue
    TM = mm(T, Mmu); al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']
    def Bf(x, y):
        y0 = sum(x[i]*T[i][j]*y[j] for i in range(4) for j in range(4))
        m1 = sum(x[i]*TM[i][j]*y[j] for i in range(4) for j in range(4))
        return y0*al + F(m1 - y0*t1, t2)*mu
    fr=[]
    for j, e2 in enumerate(fld['edges']):
        lam = e2['dlt']/e['dlt']
        a, b = coords(lam, QF(D, 1, 0), fld['th'])
        Tp = [[int(a*T[i][k]+b*TM[i][k]) for k in range(4)] for i in range(4)]
        sv = norm1(Tp)
        for p in range(len(sv)):
            for q in range(p+1, len(sv)):
                x, y = sv[p], sv[q]; bxy=Bf(x,y)
                if (e2['dlt']*bxy).trace()!=0: continue
                vx,vy=Bf(x,x),Bf(y,y)
                if vx==vy or (vx*vy-bxy*bxy).is_zero(): continue
                Xe=[[coords((vx if (i,k)==(0,0) else vy if (i,k)==(1,1) else bxy)-(e2['al'] if i==k else QF(D,0,0)),e2['al'],e2['mu'])[1] for k in range(2)] for i in range(2)]
                fr.append((j,x,y,[[vx,bxy],[bxy,vy]],Xe))
                print('edge',j,'Q',e2['Q'],'u',e2['u'],'X',Xe,'d',vx*vy-bxy*bxy, 'N(d)',(vx*vy-bxy*bxy).norm())
    f=fr[0]
    for g in fr[1:]:
        Gv=f[3]; xs=[f[1],f[2]]; ws=[g[1],g[2]]
        Cm=[[Bf(w,v) for v in xs] for w in ws]
        det=Gv[0][0]*Gv[1][1]-Gv[0][1]*Gv[1][0]
        Gi=[[Gv[1][1]/det,-Gv[0][1]/det],[-Gv[1][0]/det,Gv[0][0]/det]]
        Tm=[[Cm[i][0]*Gi[0][k]+Cm[i][1]*Gi[1][k] for k in range(2)] for i in range(2)]
        print('T from edge',f[0],'to',g[0],Tm, 'detT',Tm[0][0]*Tm[1][1]-Tm[0][1]*Tm[1][0])
    break
