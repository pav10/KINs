import sys, random, cypari2
p=cypari2.Pari(); p.allocatemem(10**9)
p('read("f1.gp")')
random.seed(int(sys.argv[3]))
def sqf(n):
    m=n;q=2
    while q*q<=m:
        if m%(q*q)==0: return False
        q+=1
    return True
Ds=[int(a) for a in sys.argv[4].split(",")] if len(sys.argv)>4 else [D for D in range(2,int(sys.argv[1])) if sqf(D)]
tot=bad=nontriv=0
for D in Ds:
  for _ in range(int(sys.argv[2])):
    while True:
        d0=random.randint(1,40); d1=random.randint(-5,5)
        if d0*d0>D*d1*d1: break
    k=random.choice([2,2,3])
    xs=[]
    for _ in range(k):
        c=[random.randint(-6,6) for _ in range(4)]; den=random.choice([1,1,2,3,4])
        xs.append(f"(({c[0]}+{c[1]}*y)+({c[2]}+{c[3]}*y)*x)/{den}")
    try:
        r=p(f"test({D},{d0},{d1},[{','.join(xs)}])")
    except cypari2.PariError as e:
        continue
    tot+=1
    if r[0]!=1: bad+=1; print("BAD",D,d0,d1,xs,r)
    if r[1]!=p('[1,0;0,1]'): nontriv+=1
print("tests",tot,"bad",bad,"nontrivial n0",nontriv)
