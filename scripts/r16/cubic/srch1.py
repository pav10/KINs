import sys, itertools; sys.path.insert(0,'.')
from cub import *
a=int(sys.argv[1]); b=int(sys.argv[2]); R=int(sys.argv[3])
pol=pari(f'(x^2-{a}*x-1)*(x-{b})-1')
K=Field(pol)
rho=pari.Mod(pari('x'),pol); u=rho**2-a*rho-1
seq={}
seq[-1]=1; seq[0]=0
for k in range(1,60): seq[k]=a*seq[k-1]+seq[k-2]
for k in range(-2,-60,-1): seq[k]=seq[k+2]-a*seq[k+1]
cache={}
def ind(z):
    key=str(z)
    if key not in cache: cache[key]=K.indec(z)
    return cache[key]
res=[]
for p,q,pp,qq in itertools.product(range(-R,R+1),repeat=4):
    al=1+p*u+pp*u**2; mu=rho+q*u+qq*u**2
    det=al**2+a*al*mu-mu**2
    if not (tp(al) and tp(det)): continue
    vals=[]
    for k in range(-6,12):
        v=al*seq[2*k-1]+mu*seq[2*k]
        if not tp(v): print('ERR'); continue
        if pari.norm(v)>10**9: continue
        if ind(v): vals.append(k)
    res.append((len(vals),(p,q,pp,qq),vals))
res.sort(reverse=True)
for r in res[:15]: print(r)
