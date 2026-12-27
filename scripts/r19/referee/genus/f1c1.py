# det class 1 (E = K(i)) and class eps targeted: delta in {1, 4, 9} and delta = eps (fundamental tp unit) for D = 3 mod 4 / 2 mod 4
import sys, random, cypari2
p=cypari2.Pari(); p.allocatemem(10**9); p('read("f1.gp")'); random.seed(11)
tot=bad=0
for D in [3,7,11,19,23,31,43,47,59,67,71,79,6,10,14,22,30]:
    e=p(f"bnfinit(y^2-{D}).fu[1]"); e=p(f"lift({e})")
    e0=int(p(f"polcoef({e},0)")); e1=int(p(f"polcoef({e},1)"))
    if e0<0: e0,e1=-e0,-e1
    deltas=[(1,0),(4,0)]
    if e0*e0-D*e1*e1==1: deltas.append((e0,e1))
    for (d0,d1) in deltas:
        for _ in range(40):
            xs=[]
            for _ in range(random.choice([2,3])):
                c=[random.randint(-5,5) for _ in range(4)]; den=random.choice([1,2,3])
                xs.append(f"(({c[0]}+{c[1]}*y)+({c[2]}+{c[3]}*y)*x)/{den}")
            try: r=p(f"test({D},{d0},{d1},[{','.join(xs)}])")
            except cypari2.PariError: continue
            tot+=1
            if r[0]!=1: bad+=1; print("BAD",D,d0,d1,xs,r)
print("tests",tot,"bad",bad)
