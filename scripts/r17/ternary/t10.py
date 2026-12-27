from gen import *
import gen
orig=gen.solve_coset
def sc(rows,rhs):
    r=orig(rows,rhs); print('  coset',None if r is None else (r[0],r[1])); return r
gen.solve_coset=sc
origb=gen.lattice_box
def lb(D,cp,lam,rad):
    print('  rad',[mp.nstr(x,5) for x in rad]); r=origb(D,cp,lam,rad); print('  pts',len(r)); return r
gen.lattice_box=lb
exec(open('t9.py').read().replace('from gen import *',''))
