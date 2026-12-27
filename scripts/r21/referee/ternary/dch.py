from math import isqrt
D=7431443
def mul(x,y): return (x[0]*y[0]+D*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def norm(x): return x[0]**2-D*x[1]**2
b1=(38165,14); m1=(40891,15)
Dch=tuple(mul(b1,b1)[k]+5*mul(b1,m1)[k]-5*mul(m1,m1)[k] for k in range(2))
print("Dch",Dch,norm(Dch))
vals=[(16357,6),(27261,10),(35439,13),(79056,29),(201729,74),(526131,193),(1376664,505)]
nd=31874400
def sq(n): return n>=0 and isqrt(n)**2==n
print([sq(nd*norm(v)*norm(Dch)) for v in vals],[sq(nd*norm(v)) for v in vals])
det=(17911295486460, 6570379020)
def issqK(x):
    nx=norm(x)
    if not sq(nx): return False
    r=isqrt(nx)
    for s in (1,-1):
        t=x[0]+s*r
        if t%2 or t<0: continue
        a2=t//2
        if not sq(a2): continue
        a=isqrt(a2)
        if a and x[1]%(2*a)==0 and a*a+D*(x[1]//(2*a))**2==x[0]: return True
        if a==0 and x[1]==0 and x[0]%D==0 and sq(x[0]//D): return True
    return False
# x is a square in K iff x*y^2... check det*v*Dch and det*v ; note tp elements; also check up to sign irrelevant (all tp)
for v in vals:
    print(v, issqK(mul(mul(det,v),Dch)), issqK(mul(det,v)))
print("det~Dch",issqK(mul(det,Dch)))
