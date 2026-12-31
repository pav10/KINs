import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""R23/RL: COMPLETE list of indecomposable values (mod U^2) of a run lattice G = gamma(I + psi X) over a cubic field,
via sails (all indecomposables mod U+) + exact representation test (Fincke-Pohst on the integral rank-6 trace form).
usage: python3 allrep.py m c1        (R17 family: v=F_m, u=F_{m-1}, n1=c1 v-u, n=v n1, h(y)=y^3+(n-c1)y^2+n y-n)
Reports for every z with Q(z) in I(K): orbit invariant |N_{E/Q}(z)| = |N_K(x^2+xy-y^2)|."""
import sys, os, itertools, json
sys.path.insert(0, _os.environ.get('SAILS_PATH', _os.path.join(_R, '..', 'sails')))
import cypari2
from sails import compute_field
pari = cypari2.Pari(); pari.allocatemem(6*10**8); pari.set_real_precision(800)
def fib(k):
    a,b=0,1
    for _ in range(k): a,b=b,a+b
    return a
m,c1=int(sys.argv[1]),int(sys.argv[2])
v,u=fib(m),fib(m-1); n1=c1*v-u; n=v*n1
hc=[-n,n,n-c1,1]   # ascending
pari(f'h=a^3+({n-c1})*a^2+({n})*a-({n})')
r=compute_field(hc); rec=r.record()
print('certified',rec.get('certified'),'disc',rec['disc'],'class number',rec.get('class_number'),'reg',rec.get('regulator'))
basis=[pari(s) for s in rec['integral_basis']]
E=lambda c: sum(int(ci)*bi for ci,bi in zip(c,basis))
M=lambda x: pari.Mod(pari.lift(pari.Mod(x,pari('h'))),pari('h'))
g=M(pari('a')); psi=1-1/g; zeta=u+v*psi; gam=1/(zeta*(psi-1))
nf=pari('NFH=nfinit(h)')
def integral(x): return pari.denominator(pari.nfalgtobasis(nf,pari.lift(x)))==1
assert integral(gam) and integral(gam*psi)
roots=pari.polroots(pari('h'),precision=3000)
emb=lambda x:[pari.subst(pari.lift(x),'a',rt).real() for rt in roots]
def tp(x): return all(e>0 for e in emb(x))
assert tp(gam) and all(1+p*1.6180339887>0 and 1-p*0.6180339887>0 for p in emb(psi))
tr=lambda x: pari.trace(x)
def B(x1,y1,x2,y2): return gam*(x1*x2+psi*(x1*y2+x2*y1)+(1+psi)*y1*y2)
zb=[M(b) for b in basis]; zero=M(0)
Bas=[(b,zero) for b in zb]+[(zero,b) for b in zb]
T=pari.matrix(6,6,[int(tr(B(p[0],p[1],q[0],q[1]))) for p in Bas for q in Bas])
tpfu=[M(E(c)) for c in rec['tpfu']]
fu=[M(pari.lift(pari.Mod(x,pari('h')))) for x in pari('bnfinit(h,1).fu')]
fu2=[x*x for x in fu]
# U+/U^2 reps: subsets of tpfu, deduplicated mod squares
upr=[]
for S in itertools.product([0,1],repeat=len(tpfu)):
    t=M(1)
    for s_,q in zip(S,tpfu):
        if s_: t=t*q
    if not any(len(pari(f'nfroots(nfinit(h), x^2-Mod({pari.lift(t*w)},h))'))>0 for w in upr): upr.append(t)
print('[U+:U^2] =',len(upr))
O0=[o for o in rec['orthants'] if o['signature']==[0,0,0]][0]
inds=[M(E(c)) for _,c in O0['indecomposables']]
print('indecomposables mod U+:',len(inds))
def reduce_tr(x):  # minimise trace over tpfu^Z (greedy)
    best=x; ch=True
    while ch:
        ch=False
        for e in fu2+[1/t for t in fu2]:
            y=best*e
            if tr(y)<tr(best): best=y; ch=True
    return best
cands=[]
for a in inds:
    a=reduce_tr(a)
    for t in upr:
        y=reduce_tr(a*t)
        if all(y!=c for c in cands): cands.append(y)
print('candidates (I/U^2 reps, possibly repeated):',len(cands))
res=[]; tot=0
GR=[[ [B(p[0],p[1],q[0],q[1]) for q in Bas] for p in Bas]]
Gemb=[[emb(GR[0][a][b]) for b in range(6)] for a in range(6)]
for bt in cands:
    be=emb(bt)
    Tb=pari.matrix(6,6,[sum(Gemb[a][b][i]/be[i] for i in range(3)) for a in range(6) for b in range(6)])
    U=pari.qflllgram(Tb); T2=pari.mattranspose(U)*Tb*U
    qm=pari.qfminim(T2,pari('3.000001'),flag=2)
    Mv=qm[2]; tot+=len(Mv)
    for col in range(len(Mv)):
        w=U*Mv[col]
        c=[int(pari.round(w[i])) for i in range(6)]
        x=sum(c[i]*zb[i] for i in range(3)); y=sum(c[3+i]*zb[i] for i in range(3))
        if B(x,y,x,y)==bt:
            nz=abs(int(pari.norm(x*x+x*y-y*y)))
            res.append((str(pari.lift(bt)),c,nz))
print('vectors enumerated',tot)
vals={}
for b,c,nz in res: vals.setdefault(b,set()).add(nz)
print('represented candidates:',len(vals))
for b,s in vals.items(): print(' ',b,' |N(z)|:',sorted(s))
off=[b for b,s in vals.items() if s!={1}]
print('OFF-ORBIT values:',len(off))
# ---- independent indecomposability check (all b in O_K with 0 << b << beta, weighted-box Fincke-Pohst) ----
Oemb=[emb(b) for b in zb]
def indec_check(bt):
    if abs(int(pari.norm(bt)))>int(rec['disc']): return False   # KY (26b Lemma 0)
    be=emb(bt)
    Tb=pari.matrix(3,3,[sum(Oemb[a][i]*Oemb[b][i]/be[i]**2 for i in range(3)) for a in range(3) for b in range(3)])
    U=pari.qflllgram(Tb); T2=pari.mattranspose(U)*Tb*U
    qm=pari.qfminim(T2,pari('3.000001'),flag=2)
    for col in range(len(qm[2])):
        w=U*qm[2][col]
        for sg in (1,-1):
            x=sg*sum(int(pari.round(w[i]))*zb[i] for i in range(3))
            if x!=bt and tp(x) and tp(bt-x): return False
    return True
# ---- square classes mod (K^x)^2 ----
reps=[]
def sqcl(al):
    for i,b in enumerate(reps):
        if len(pari(f'nfroots(NFH, x^2-Mod({pari.lift(al*b)},h))'))>0: return i
    reps.append(al); return len(reps)-1
F={}
a_,b_=1,0  # F_{-1}=1, F_0=0
def Fib(k):
    if k>=0: return fib(k)
    return (1 if (k+1)%2==0 else -1)*fib(-k)
runcl={}
for k in range(-8,9):
    p=gam*(Fib(2*k-1)+Fib(2*k)*psi)
    if tp(p) and indec_check(p): runcl[k]=sqcl(p)
print('run: k with gamma p_k indecomposable ->class',runcl)
allcl=set(runcl.values())
for b,s in vals.items():
    bt=M(pari(b)); ok=indec_check(bt); cl=sqcl(bt); allcl.add(cl)
    print('  value',b,'N(beta)=',int(pari.norm(bt)),'indec(indep)=',ok,'class',cl,'(run class)' if cl in runcl.values() else '(NEW class)','|N(z)|',sorted(s))
print('s_sq(M) =',len(allcl),' run classes',len(set(runcl.values())))
seenw=set()
for b,c,nz in res:
    if nz!=1 and b not in seenw:
        seenw.add(b); print('  witness z coords (e1: zk basis, e2: zk basis):',c,'|N(z)|=',nz,'value',b)
