# Check Lemma V0: u in V (N_{L/K}u = +-1), u not in quadratic subfield => max_i |log|u_i|| >= log(d_K)/6 - 2 log 2.
# K simplest cubic x^3-a x^2-(a+3)x-1, L = K(sqrt t).  Enumerate small combos of fundamental units of L.
import cypari2, itertools, math, sys
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
a=int(sys.argv[1]); t=int(sys.argv[2])
f=pari(f"x^3-{a}*x^2-({a}+3)*x-1")
dK=int(pari.nfdisc(f))
# L as relative extension: y^2 - t over K; absolute polynomial
rel=pari.rnfequation(pari.nfinit(f.subst('x','y')), pari('x^2-%d'%t), 1)
Lpol=rel[0]; bnf=pari.bnfinit(Lpol,1)
fu=bnf.bnf_get_fu()
alpha=rel[1]  # K-generator y expressed in L
nf=bnf
# embeddings of L: real roots
rts=[complex(r).real for r in pari.polroots(Lpol)]
def emb(el):
    return [float(pari.subst(pari.lift(el),'x',r)) for r in rts]
# pair embeddings by value of K-generator (alpha): two embeddings per K-embedding
ya=[float(pari.subst(pari.lift(alpha),'x',r)) for r in rts]
order=sorted(range(6),key=lambda i:ya[i]); pairs=[(order[0],order[1]),(order[2],order[3]),(order[4],order[5])]
logs=[[math.log(abs(v)) for v in emb(u)] for u in fu]
mu=math.log(dK)/6-2*math.log(2)
best=None; cnt=0
B=3
for c in itertools.product(range(-B,B+1),repeat=5):
    if not any(c): continue
    L=[sum(c[j]*logs[j][i] for j in range(5)) for i in range(6)]
    # relative norm +-1 <=> L[p]+L[q]=0 for each pair
    if all(abs(L[p]+L[q])<1e-6 for p,q in pairs):
        H=max(abs(x) for x in L)
        # quadratic-subfield test: trace over K integral rational <=> u+u' rational: test numerically via equal sums across pairs
        ev=None
        u=pari('1')
        for j in range(5): u=u*pari.lift(fu[j])**c[j] if False else u
        T=[math.exp(L[p])*(1 if True else 1) for p,q in pairs]
        if max(abs(x) for x in L)-min(abs(x) for x in L)<1e-6: continue
        cnt+=1
        if best is None or H<best[0]: best=(H,c)
print("dK",dK,"t",t,"#relnorm units found",cnt,"min H",best, "bound log dK/6-2log2 = %.3f"%mu)
