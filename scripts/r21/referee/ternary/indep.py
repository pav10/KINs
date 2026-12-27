# Independent check (no repo code). Elements of Z[sqrt D] as (a,b), D = 3 mod 4 or 2 mod 4.
import sys, itertools
from math import isqrt
D=int(sys.argv[1]); mode=sys.argv[2]; Mt=eval(sys.argv[3])
def mul(x,y): return (x[0]*y[0]+D*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def sub(x,y): return (x[0]-y[0],x[1]-y[1])
def sc(k,x): return (k*x[0],k*x[1])
def pos(x):  # x[0]+x[1]sqrtD > 0
    a,b=x
    if a>=0 and b>=0: return a>0 or b>0
    if a<=0 and b<=0: return False
    if a>0: return a*a>D*b*b
    return D*b*b>a*a
def tp(x): return pos(x) and pos((x[0],-x[1]))
def norm(x): return x[0]**2-D*x[1]**2
# squarefree, residue
def sqfree(n):
    p=2
    while p*p<=n:
        if n%(p*p)==0: return False
        p+=1
    return True
print("D mod 4",D%4,"squarefree",sqfree(D))
# CF of sqrt D
a0=isqrt(D); m,d,a=0,1,a0; cf=[a0]
while True:
    m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; cf.append(a)
    if a==2*a0: break
print("CF",cf, "s",len(cf)-1)
s=len(cf)-1; assert s==6
# convergents p_i+q_i sqrtD
P=[1,a0]; Qq=[0,1]
cfl=cf+cf[1:]*6
for k in range(1,5*s+2):
    P.append(cfl[k]*P[-1]+P[-2]); Qq.append(cfl[k]*Qq[-1]+Qq[-2])
conv=[(P[i+1],Qq[i+1]) for i in range(len(P)-1)]  # conv[i] = p_i + q_i sqrtD, i>=0 ... conv[-1] index shift
# alpha_{-1}=1, alpha_i = p_i+q_i sqrtD ; tp ones: odd i (and -1)
al=[(1,0)]+conv  # al[k] = alpha_{k-1}
# edges: E_j from al[2j] to al[2j+2] (k-1 = 2j-1 odd), mu = al[2j+1], length cf[2j+1]
edges=[]
for j in range(2*s):  # cover two periods
    A0,mu,A2=al[2*j],al[2*j+1],al[2*j+2]
    u=cfl[2*j+1]
    assert add(A0,sc(u,mu))==A2
    edges.append((A0,mu,u))
eps=edges[s//2][0]
print("eps", eps, "norm",norm(eps))
semi={}
for k,(A0,mu,u) in enumerate(edges):
    for t in range(u+1):
        semi.setdefault(add(A0,sc(t,mu)),(k,t))
# Gram
if mode=='A':
    al0,mu0,u1=edges[0]; n=1+u1
    Y=[[(n if i==j else 0)-Mt[i][j] for j in range(3)] for i in range(3)]
    G=[[add(al0 if i==j else (0,0), sc(Y[i][j],mu0)) for j in range(3)] for i in range(3)]
else:
    b1,mu1,_=edges[1]
    Y=[[Mt[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)]
    G=[[add(b1 if i==j else (0,0), sc(Y[i][j],mu1)) for j in range(3)] for i in range(3)]
print("edges0..2 alpha,mu,u:",edges[:3])
# tp definite: leading minors
m1=G[0][0]; m2=sub(mul(G[0][0],G[1][1]),mul(G[0][1],G[1][0]))
def det3(G):
    t1=mul(G[0][0],sub(mul(G[1][1],G[2][2]),mul(G[1][2],G[2][1])))
    t2=mul(G[0][1],sub(mul(G[1][0],G[2][2]),mul(G[1][2],G[2][0])))
    t3=mul(G[0][2],sub(mul(G[1][0],G[2][1]),mul(G[1][1],G[2][0])))
    return add(sub(t1,t2),t3)
dt=det3(G)
print("tp-definite (leading minors tp):",tp(m1),tp(m2),tp(dt), "det",dt,"N(det)",norm(dt))
# enumerate y in Z^3 box (frame span) ; values that are semiconvergents in [1, eps)
def Q(y):
    r=(0,0)
    for i in range(3):
        for j in range(3):
            if y[i] and y[j]: r=add(r,sc(y[i]*y[j],G[i][j]))
    return r
B=int(sys.argv[4]) if len(sys.argv)>4 else 12
vals={}
for y in itertools.product(range(-B,B+1),repeat=3):
    if y<=tuple(-t for t in y): continue
    v=Q(y)
    if v in semi and semi[v][0]<s//2+ (0):
        vals.setdefault(v,[]).append(y)
    elif v in semi: vals.setdefault(v,[]).append(y)
for v in sorted(vals,key=lambda v:semi[v]): print("value",v,"edge,pos",semi[v],"vectors",vals[v][:3])
# square classes
def issq_int(n): return n>=0 and isqrt(n)**2==n
def issqK(x):
    nx=norm(x)
    if not issq_int(nx): return False
    r=isqrt(nx)
    for sgn in (1,-1):
        t=x[0]+sgn*r
        if t%2: continue
        a2=t//2
        if not issq_int(a2): continue
        a=isqrt(a2)
        if a==0:
            # x = D b^2
            if x[1]==0 and x[0]%D==0 and issq_int(x[0]//D): return True
            continue
        if x[1]%(2*a)==0:
            b=x[1]//(2*a)
            if a*a+D*b*b==x[0]: return True
    return False
V=list(vals)
inwin=[v for v in V if semi[v][0]<s//2]
print("# distinct semiconvergent values in [edges 0..2]:",len(inwin), " outside:", [(semi[v]) for v in V if semi[v][0]>=s//2])
cls=[]
for v in V:
    if not any(issqK(mul(v,c)) for c in cls): cls.append(v)
print("# classes mod K^x2 among found values:",len(cls))
