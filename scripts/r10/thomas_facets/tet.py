from sympy import *
from sympy.matrices.normalforms import smith_normal_form
a,y=symbols('a y')
def setup(av):
    b=2*av+3
    f=expand(y*(y-av)*(y-b)-1)
    def vec(h):
        p=Poly(rem(expand(h),f,y),y); return [p.coeff_monomial(1),p.coeff_monomial(y),p.coeff_monomial(y**2)]
    return vec
for av in range(3,9):
    vec=setup(av)
    w=y*(av-y)**2; uw=(av-y)**2
    M=Matrix([vec(1),vec(w),vec(uw)]).T  # columns
    d=M.det(); Mi=M.inv()
    # lattice points x in Z^3: lambda = Mi x ; coset reps: lambda for x = e1,e2,e3 generate L*/Z^3
    gens=[Mi[:,i] for i in range(3)]
    pts=set()
    import itertools
    # enumerate group generated
    frontier=[(0,0,0)]; pts={(0,0,0)}
    while frontier:
        new=[]
        for p in frontier:
            for g in gens:
                q=tuple((Rational(p[i])+g[i])%1 for i in range(3))
                if q not in pts: pts.add(q); new.append(q)
        frontier=new
    low=[p for p in pts if sum(p)<1 and p!=(0,0,0)]
    on=[p for p in pts if sum(p)==1]
    print(av,'det',d,'#group',len(pts),'below(Σλ<1):',low[:5],'on T2:',len(on), 'levels', sorted(set(sum(p) for p in pts))[:6])
