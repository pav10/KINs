from glue2 import *
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
D,d,G=setup(30,29,0,707221,28)
def idnorm(D,xs):
    w=omega(D); cols=[]
    for x in xs:
        for z in (x,x*w): cols.append([int(c) for c in co(D,z)])
    H=hermite_normal_form(Matrix(cols).T); return abs(H.det()) if H.shape[1]==2 else None
print(ext_row(D,QF(D,1,0),QF(D,0,0)), ext_row(D,QF(D,2,0),QF(D,3,0)))
x=QF(D,F(-707339,2),F(1,2)); y=QF(D,-707194,1)
print(idnorm(D,[x,y]), x.norm(), y.norm())
