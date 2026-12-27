# 2-adic: for t odd (z = t - a), is F(x,z) = x^2 + a x z - c^2 z^2 ever a 2-adic square (x in Z_2 free)?
M=2**9
def sq2(v):  # v mod M: can it be a 2-adic square (or undetermined)?
    if v%M==0: return True
    k=0
    while v%2==0: v//=2; k+=1
    if k%2: return False
    return (v%8==1) if k<=9-3 else True
res={}
for a in range(32):
  for c in range(1,32):
    poss=False
    for x in range(64):
      for z0 in range(64):
        z=z0
        if (z+a)%2==0: continue   # t = z + a must be odd
        if sq2((x*x+a*x*z-c*c*z*z)%M): poss=True; break
      if poss: break
    res[(a%32,c%32)]=poss
bad=sorted({(a%8,c%4) for (a,c),p in res.items() if not p})
good=sorted({(a%8,c%4) for (a,c),p in res.items() if p})
print('obstructed (a mod 8, c mod 4) classes:', bad); print('mixed check:', set(bad)&set(good))
