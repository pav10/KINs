from base import *
D,d,G=setup(30,29,0,707221,28)
eps=d['eps']; print(D, eps, eps.norm())
for i in (5,8):
    g=G(i); print(i, classes(D,g)[1] and [len(v) for v in classes(D,g)[1]], len(classes(D,g)[0]))
    ge=[[eps*x for x in row] for row in g]
    cl,per=classes(D,ge); print(' eps', len(cl), [len(v) for v in per])
    cl,per=classes(D,diag_sum(g,ge)); print(' sum', len(cl), [len(v) for v in per])
