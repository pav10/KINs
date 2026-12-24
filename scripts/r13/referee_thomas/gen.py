import sys, os, time, pickle, itertools
from fractions import Fraction as F
from collections import Counter
from multiprocessing import Pool
import aud
from aud import Fld, Lat, analyze, pari
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r11", "thomas"))
import th   # repo tool, used ONLY to produce candidate overlattice bases (re-validated by aud.Lat)

def gammas(K,al,be):
    A=[x*y for x,y in zip(K.emb(al),K.emb(be))]
    bs=[K.emb(e) for e in ((1,0,0),(0,1,0),(0,0,1))]
    W=pari.matrix(3,3,[pari(str(sum(bs[i][k]*bs[j][k]/A[k] for k in range(3)))) for i in range(3) for j in range(3)])
    V=pari.qfminim(W,pari('3.0000001'),flag=2)[2]
    out=[(0,0,0)]
    for t in range(len(V)):
        g=tuple(int(V[i,t]) for i in range(3))
        if K.tp(aud.add(K.mul(al,be),tuple(-x for x in K.mul(g,g)))): out.append(g)
    return out
def to_th(KT,K,x):
    y=K.to_y(x); return sum(int(y[i])*KT.rho**i for i in range(3))
def lattices(K,KT,G,over=True,limit=400):
    """free lattice + maximal classical overlattices (as aud.Lat)"""
    one=(F(1),F(0),F(0)); z=(F(0),)*3
    ybasis=[K.from_y([F(1),0,0]),K.from_y([0,F(1),0]),K.from_y([0,0,F(1)])]
    zb=[(e,z) for e in ybasis]+[(z,e) for e in ybasis]
    L0=Lat(K,G,zb); res=[('free',L0)]
    if not over: return res
    d=aud.add(K.mul(G[0][0],G[1][1]),tuple(-x for x in K.mul(G[0][1],G[1][0])))
    yy=K.to_y(d); nd=abs(int(pari.norm(pari.Mod(pari(f"{yy[0]}+({yy[1]})*y+({yy[2]})*y^2"),K.pol))))
    if all(e<2 for e in pari.factor(nd)[1]): return res
    GT=[[to_th(KT,K,G[i][j]) for j in range(2)] for i in range(2)]
    F0=th.free_lattice(KT,GT); cb=[th.vec_coords(KT,v) for v in F0.zb]
    ml,ns=th.maximal_overlattices(KT,GT,cb,limit=limit)
    for cbm,sk in ml:
        zbm=[(K.from_y(list(c[:3])),K.from_y(list(c[3:]))) for c in cbm]
        if zbm==zb: continue
        res.append(('max',Lat(K,G,zbm)))
    return res

def targets(K):
    a=K.a
    return [(1,0,n) for n in range(0,a+3)]+[(1,m,n) for m in range(1,a) for n in range(1,a+4)]

def work(args):
    try: return work_(args)
    except BaseException as e:
        import traceback; return 0,Counter({'CRASH '+traceback.format_exc()[-300:]:1}),Counter(),[]
def work_(args):
    a,mode,chunk,nch=args
    K=Fld(a); KT=th.Field(a); fail=Counter(); stats=Counter(); best=[]; nl=0
    tg=targets(K); b=K.b
    if mode=='generic':
        els=[(0,x) for x in tg]+[(1,K.mul(K.rho,x)) for x in tg]
        pairs=[(x,y) for (k1,x),(k2,y) in itertools.combinations_with_replacement(els,2) if not (k1==1 and k2==1)]
        seeds=((al,be,g) for idx,(al,be) in enumerate(pairs) if idx%nch==chunk for g in gammas(K,al,be))
    elif mode=='YY':
        # two cone-0 targets v,v' with v-v' q-isotropic of p=2: B(v,v')=(0,(m+m')/2,t)
        pairs=[(x,y) for x,y in itertools.combinations_with_replacement(tg,2) if (x[1]+y[1])%2==0]
        def gen():
            for idx,(x,y) in enumerate(pairs):
                if idx%nch!=chunk: continue
                for t in range(-3*a,3*a+1):
                    g=(0,(x[1]+y[1])//2,t)
                    if K.tp(aud.add(K.mul(x,y),tuple(-z for z in K.mul(g,g)))): yield x,y,g
        seeds=gen()
    else:
        # isotropic-plane seeds: Gram [[nu1+k1 th, h+t th],[h+t th, nu2+k2 th]]
        nu1,nu2,h=dict(I=(1,1,0),II=(1,2,0),hex=(2,2,1),F5=(2,3,1))[mode]
        def gen():
            idx=0
            for k1 in range(0,(a+3)*nu1+1):
                for k2 in range(0,(a+3)*nu2+1):
                    idx+=1
                    if idx%nch!=chunk: continue
                    al=(nu1,0,k1); be=(nu2,0,k2)
                    if not (K.tp(al) and K.tp(be)): continue
                    for t in range(-40,41):
                        g=(h,0,t)
                        if K.tp(aud.add(K.mul(al,be),tuple(-x for x in K.mul(g,g)))): yield al,be,g
        seeds=gen()
    for al,be,g in seeds:
        G=[[al,g],[g,be]]
        try: Ls=lattices(K,KT,G)
        except Exception as e:
            stats['gen error']+=1; continue
        for kind,L in Ls:
            if not (L.classical and L.module): fail['invalid lattice from generator']+=1; continue
            nl+=1
            res=analyze(K,L,fail,stats,(a,mode,al,be,g,kind))
            tot=sum(res['tau'])
            best.append((tot,res['tau'],res['sizes'],res['types'],(al,be,g,kind)))
            best.sort(key=lambda r:-r[0]); best=best[:5]
    return nl,fail,stats,best

if __name__=='__main__':
    a=int(sys.argv[1]); mode=sys.argv[2]; nch=int(sys.argv[3]); nw=int(sys.argv[4]) if len(sys.argv)>4 else 4
    sub=int(sys.argv[5]) if len(sys.argv)>5 else nch   # run only first `sub` chunks
    t0=time.time()
    with Pool(nw) as P: out=P.map(work,[(a,mode,c,nch) for c in range(sub)],chunksize=1)
    nl=sum(o[0] for o in out); fail=Counter(); stats=Counter(); best=[]
    for o in out:
        for k,v in o[1].items():
            if isinstance(v,int): fail[k]+=v
            else: fail[k]=v
        stats.update(o[2]); best+=o[3]
    best.sort(key=lambda r:-r[0])
    print('a',a,mode,'chunks',sub,'/',nch,'lattices',nl,'time',round(time.time()-t0,1))
    print(' FAILURES:',dict(fail) if fail else 'none')
    print(' stats:',sorted((str(k),v) for k,v in stats.items() if not isinstance(k,tuple)))
    sz=Counter(); 
    for k,v in stats.items():
        if isinstance(k,tuple): sz[k[1:]]+=v
    print(' top class-size patterns:',sorted(sz.items(),key=lambda kv:-(sum(kv[0][0])+sum(kv[0][1])))[:10])
    for r in best[:5]: print('  best',r)
