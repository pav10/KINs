import sys, random, itertools, numpy as np, cypari2
pari=cypari2.Pari()
a=int(sys.argv[1]); N=int(sys.argv[2]); half=len(sys.argv)>3
def mul(p,q):
    rr=[0]*5
    for i in range(3):
        for j in range(3): rr[i+j]+=p[i]*q[j]
    for k in (4,3):
        c=rr[k]; rr[k]=0; rr[k-1]+=a*c; rr[k-2]+=(a+3)*c; rr[k-3]+=c
    return rr[:3]
def add(*ps): return [sum(t) for t in zip(*ps)]
r=np.roots([1,-a,-(a+3),-1]).real
tp=lambda p: all(p[0]+p[1]*t+p[2]*t*t>1e-9 for t in r)
T1=lambda p:p[0]+p[2]
pari(f'NF=nfinit(y^3-{a}*y^2-({a}+3)*y-1)')
def issq(p): return len(pari(f'nfroots(NF, x^2-({p[0]}+{p[1]}*y+{p[2]}*y^2))'))>0
B3=[[1,0,0],[0,1,0],[0,0,1]]; Z=[0,0,0]
vecs=[(e,Z) for e in B3]+[(Z,e) for e in B3]
def analyze(al,be,ga):
    # Q(x,y)=al x^2+2 be xy+ga y^2 ; be may be half-integral -> pass 2be as be2
    be2=be
    def Bv(v,w):
        x,y=v;X,Y=w
        return 2*T1(mul(al,mul(x,X)))+T1(mul(be2,add(mul(x,Y),mul(X,y))))+2*T1(mul(ga,mul(y,Y)))
    G=[[Bv(v,w) for w in vecs] for v in vecs]   # = 2b
    M=pari.matrix(6,6,[c for row in G for c in row])
    if pari.matdet(M)<=0 or min(pari.qfjacobi(M)[0])<=0: return None
    res=pari.qfminim(M,4,flag=2)
    vals=[];hrep=False
    for j in range(int(res[0])//1 and len(res[2])):
        c=[int(res[2][i,j]) for i in range(6)]
        x=c[:3];y=c[3:]
        q=add(mul(al,mul(x,x)),mul(be2,mul(x,y)),mul(ga,mul(y,y)))
        if T1(q)==1: vals.append(q)
        elif q==[1,1,1]: hrep=True
    reps=[]
    for v in vals+([[1,1,1]] if hrep else []):
        if not any(issq(mul(v,w)) for w in reps): reps.append(v)
    return len(reps),reps
Dp=[]
for p2 in range(0,a+3):
    for p1 in range(-(a*a+3*a+3),1):
        p=[1-p2,p1,p2]
        if tp(p): Dp.append(p)
pool=Dp+[[1,1,1],[1,0,0]]
best=0;random.seed(int(sys.argv[4]) if len(sys.argv)>4 else 1)
for _ in range(N):
    al=random.choice(pool); ga=random.choice(pool)
    be=[random.randint(-3,3) for _ in range(3)]
    if not half: be=[2*t for t in be]
    if not tp(add([4*t for t in mul(al,ga)],[-t for t in mul(be,be)])): continue
    R=analyze(al,be,ga)
    if R and R[0]>best: best=R[0]; print(best,al,be,ga,R[1],flush=True)
print("best",best)
