# rigorous: F mod 64 with valuation k in {0,2} and unit ≡ 1 mod 8 => 2-adic square (needs precision k+3<=5<6).
# F mod 64 depends on a mod 64, c mod 32 (c^2 mod 64), x,z mod 64. t odd <=> z+a odd.
def cert(a,c):
    for x in range(64):
        for z in range(64):
            if (z+a)%2==0: continue
            v=(x*x+a*x*z-c*c*z*z)%64
            if v==0: continue
            k=0
            while v%2==0: v//=2;k+=1
            if k in (0,2) and v%8==1: return True
    return False
# obstruction proof: F mod 8 never square-compatible
def obst(a,c):
    for x in range(8):
        for z in range(8):
            if (z+a)%2==0: continue
            v=(x*x+a*x*z-c*c*z*z)%8
            # v could be a square class mod 8 only if v in {0,1,4}
            if v in (0,1,4): return False
    return True
bad=[];unres=[]
for a in range(64):
    for c in range(32):
        if cert(a,c): continue
        if obst(a%8,c%8): bad.append((a%8,c%4))
        else: unres.append((a,c))
print('obstructed classes',sorted(set(bad))); print('unresolved',unres[:20],len(unres))
