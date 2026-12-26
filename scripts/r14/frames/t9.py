# (a) frame Gram == interior_lattice (same values) ; (b) A-lemma ; (c) generic members of a=9 family: s classes
from diag import *
from frame import frameG
from lattice import exact_sq_classes
from flist import cf_period
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
for (U,a,r,i,ip,m) in [(10,9,1,1,8,3),(11,9,2,1,8,3),(10,9,3,1,8,3),(11,9,4,1,8,3),(10,9,6,1,8,3)]:
    P=runP(U,a,a,r); h,g,h2,t0=tvals(P); assert h%2==1
    n=len(P); found=0
    for k in range(1,60):
        t=t0+k*h
        if t%2==0: continue
        D,y,n0=yfield(P,t)
        if not sqfree(D) or cf_period(D)[:-1]!=P: continue
        d=run_data(P,t)
        G1=frameG(d,i,ip,m); G2,_=interior_lattice(d['G'],a,i,ip,m)
        v1=values(D,G1); v2=values(D,G2)
        same = [set(map(lambda q:(q.a,q.b),x)) for x in v1]==[set(map(lambda q:(q.a,q.b),x)) for x in v2]
        # A-lemma on all sail points of the period
        bt=d['beta']; x0=F(g,h); ok=True
        pts=[]
        for j in range(0,r+2):
            u=P[2*j]  # u_j = P_{2j+1}
            for q in range(0,u+1):
                if (j,q) in [(0,0)] or (j==r+1 and q==u): continue
                if q==u: continue
                pts.append((j,q))
        def elt(j,q): return bt(2*j-1)+bt(2*j)*q
        for (j,q) in pts:
            x=elt(j,q); A=-(x - QF(D,0,0)).b*2 if D%4==1 else None
            # x = p - A y', y' = (t - sqrt D)/2 -> coefficient of sqrtD is A/2
            A=x.b*2; p=x.a+A*F(t,2)-A*t  # p - A*t/2 = x.a  => p = x.a + A t/2 ; N = p - tA
            p=x.a+A*F(t,2); c=(p-t*A)/A
            jb,qb=r+1-j,u-q; xb=elt(jb,qb); Ab=xb.b*2
            if c-x0!=Ab/(h*A): ok=False
            if not (d['eps']*x.conj()==xb): ok=False
        cl,pe=exact_sq_classes(D,G1,basisK(D))
        print((U,a,r),'k',k,'D',D,'frame==ideal',same,'Alemma+mirror',ok,'classes',len(cl),'s',2*r+4,pe)
        found+=1
        if found>=2: break
