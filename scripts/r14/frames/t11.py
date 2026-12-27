from lib import *
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
bad=0; tot=0
for (U,a,r) in [(10,9,1),(11,9,2),(11,9,3),(5,4,4),(2,1,5),(7,6,3)]:
  P=runP(U,a,a,r); h,g,h2,t0=tvals(P)
  for k in [1,2,5]:
    t=t0+k*h; d=run_data(P,t); D=d['D']; bt=d['beta']; x0=F(g,h)
    def elt(j,q): return bt(2*j-1)+bt(2*j)*q
    sq=QF(D,0,1)
    for j in range(0,r+2):
        u=P[2*j]
        for q in range(0,u):
            if (j,q)==(0,0): continue
            x=elt(j,q)
            # x = p - A y'; y' = t - y ; write x in basis 1, y: x = X0 + X1 y => -A y' = -A t + A y => A = X1
            yy=d['y']; X1=x.b/yy.b; X0=x.a-X1*yy.a; A=X1; p=X0+A*t
            c=(p-t*A)/A
            xb=elt(r+1-j,u-q); Ab=xb.b/yy.b
            tot+=1
            if not (c-x0==Ab/(h*A) and d['eps']*x.conj()==xb): bad+=1; print('bad',(U,a,r),k,(j,q))
print('checked',tot,'bad',bad)
