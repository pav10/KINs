import mpmath as mp
mp.mp.dps=400
lam=(1+mp.sqrt(5))/2; lp=-1/lam
def fib(m):
    a,b=0,1
    for _ in range(m): a,b=b,a+b
    return a
bad=[]
for m in range(11,1200,6):
    mp.mp.dps=int(0.21*m*4)+60; lam=(1+mp.sqrt(5))/2; lp=-1/lam
    v=fib(m);u=fib(m-1)
    E=14*u**3+15*u**2*v+12*u+4*v; kap=13*u**3+16*u**2*v+12*u+4*v
    A=lambda x: v*kap*(x**3-2*x**2+1)+(x-1)*(u**2*(x+1)+mp.mpf(E)/v)
    B=lambda x: mp.mpf(u)/v*(x-1)+1
    et=mp.mpf(1)/v**2
    pts=[(lp,-1),(lp+et,1),(1,1),(1+et,-1),(lam-et,-1),(lam,1)]
    for x,s in pts:
        a,b=A(x),B(x)
        # f=jA+B has sign s for all j>=1  <=>  s*A>=0 and s*(A+B)>0
        if not (s*a>=0 and s*(a+b)>0): bad.append((m,x,s))
print('test-point sign failures (m=11..1199, m=5 mod 6):',bad)
# irreducibility side claim f(lam')<0 already included (pts[0]).
