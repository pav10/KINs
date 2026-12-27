import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""R22/CO: Proposition R constants on line-family certificates: rho = log(d sqrt(5^3)/sqrt N(det G)), det G = gamma^2(1+psi-psi^2);
run bound rho/log(lam)+1 vs certified run; index bound Y_M = e^rho for other orbits."""
import sys, math
sys.path.insert(0,(_R + '/scripts/r17/referee/cubic')); sys.path.insert(0,(_R + '/scripts/r18/cubic'))
from aud17 import Field
from fractions import Fraction as Fr
from family import data, coeffs, Dval
lam=(1+5**.5)/2
for m,s,run in ((17,4,16),(23,4,22),(29,2,28),(35,4,34)):
    d=data(m); v,u=d['v'],d['u']; j=(v+1)//2+v*s
    cf,n1,n=coeffs(d,j); K=Field(list(cf)); D=abs(Dval(d,j))
    pm1=[Fr(-1),Fr(1),Fr(0)]; zeta=[Fr(u),Fr(v),Fr(0)]; gam=K.inv(K.mul(zeta,pm1))
    eta=[Fr(1),Fr(1),Fr(-1)]
    detG=K.mul(K.mul(gam,gam),eta); NdG=abs(K.norm(detG))
    assert NdG.denominator==1
    rho=math.log(D)+0.5*math.log(125)-0.5*math.log(NdG)
    print(f'm={m}: log d={math.log(D):.1f}  log N(detG)={math.log(NdG):.1f}  rho={rho:.1f}  run bound {rho/math.log(lam)+1:.1f} (crude {(math.log(D)+3*math.log(2)+1.5*math.log(5))/math.log(lam)+1:.1f})  certified run {run}  log Y_M={rho:.1f} (log v={math.log(v):.1f})')
