# brute-force check of the lattice-geometry claims in Lemma P (D12, hex, F5): sets of points of Z^2 pairwise
# differing by vectors of H-norm <= 3, pairwise incongruent mod 2 (classes of size 3 or 4), translated to contain 0.
import itertools
H={'I':((1,0),(0,1)),'D12':((1,0),(0,2)),'hex':((2,1),(1,2)),'F5':((2,1),(1,3))}
for name,((h11,h12),(_,h22)) in H.items():
    nrm=lambda x:h11*x[0]**2+2*h12*x[0]*x[1]+h22*x[1]**2
    V=[(x,y) for x in range(-4,5) for y in range(-4,5) if 0<nrm((x,y))<=3]
    adm=lambda x,y: nrm((x[0]-y[0],x[1]-y[1]))<=3 and ((x[0]-y[0])%2,(x[1]-y[1])%2)!=(0,0)
    sets={3:[],4:[]}
    for k in (3,4):
        for S in itertools.combinations(V,k-1):
            P=((0,0),)+S
            if all(adm(x,y) for x,y in itertools.combinations(P,2)): sets[k].append(P)
    def diffs(P): return {(x[0]-y[0],x[1]-y[1]) for x in P for y in P if x!=y}
    allV=set(V)
    ok3=all(len(diffs(P))>=0 for P in sets[3])
    # claim: for any class C (size>=3) and any admissible difference x' of a class C' with C' of size>=2 in same lattice:
    # in D12 4-class: diffs = all V; 3-classes: contain +-n1 and +-n2
    print(name,'#3-sets',len(sets[3]),'#4-sets',len(sets[4]),
          '4-sets cover V:',all(diffs(P)==allV for P in sets[4]) if sets[4] else None,
          '3-sets diffs:',sorted({tuple(sorted(diffs(P))) for P in sets[3]})[:2] if name!='D12' else
          all({(1,0),(0,1)}<=diffs(P) for P in sets[3]))
    # cross claim for (3,3): any two 3-classes share a difference
    if name!='I': print('   any two 3-classes share a difference:', all(diffs(P)&diffs(R) for P in sets[3] for R in sets[3]),
          ' every admissible single difference (2-class) lies in diffs of every 4-class:', all(allV<=diffs(P) for P in sets[4]),
          ' ... of every 3-class:', all(allV<=diffs(P) for P in sets[3]))
