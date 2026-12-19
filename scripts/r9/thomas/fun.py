import sys
from th import *
for a in [3,4,5,6]:
    K=Field(a); rho=K.rho; phi=K.b-rho
    tg=Targets(K)
    funs=sorted(tg.byfun, key=lambda c:-len(tg.byfun[c]))
    for c in funs:
        # delta element
        delta=sum(c[j]*K.dual[j] for j in range(3))
        f=lambda x: int(pari.trace(delta*x))
        t00=f(1+0*rho); tc=f(phi); tv=f(rho*phi)
        tR = [f(rho*(1)), f(rho*phi), f(rho*rho*phi)]
        print(a, c, len(tg.byfun[c]), 'Tr(d*x_cv)=%d+%d c+%d v'%(t00,tc,tv), ' Tr(d*rho*x_cv)=%d+%d c+%d v'%tuple(tR), 'delta f\'=',pari.lift(delta*pari.deriv(K.pol)))
