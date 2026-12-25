from lib import *
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
U,a,r=10,9,1
P=runP(U,a,a,r); h,g,h2,t0=tvals(P); t=t0+3*h
d=run_data(P,t); D=d['D']; bt=d['beta']; x0=F(g,h)
def elt(j,q): return bt(2*j-1)+bt(2*j)*q
for (j,q) in [(0,1),(0,5),(1,0),(1,3),(2,0),(2,4)]:
    u=P[2*j]; x=elt(j,q); A=x.b*2; p=x.a+A*F(t,2); c=(p-t*A)/A
    xb=elt(r+1-j,u-q); Ab=xb.b*2
    print((j,q),'A',A,'Ab',Ab,'c-x0',c-x0, Ab/(h*A), 'mirror', d['eps']*x.conj()==xb, d['eps']*x.conj()==xb*(-1))
