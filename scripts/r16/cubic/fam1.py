import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,_R+'/scripts'); import os
os.environ.setdefault('SAILS_PATH','/home/user/sails')
import r7_cubic as R
pari=R.pari
def run(a,b,J=12):
    x=pari('x')
    pol=pari(f'(x^2-{a}*x-1)*(x-{b})-1')
    nf=pari.nfinit(pol)
    zk=pari.nfbasis(pol)
    idx=pari.sqrtint(pari.poldisc(pol)//pari.nfdisc(pol))
    O=R.Order(pol,[pari.lift(pari.Mod(z,pol)) for z in zk])
    print('a,b',a,b,'index',idx, 'disc',pari.nfdisc(pol), 'roots',[float(pari.real(r)) for r in pari.polroots(pol)])
    F=[1,0]  # F_{-1},F_0
    seq={-1:1,0:0}
    for k in range(1,2*J+2): seq[k]=a*seq[k-1]+seq[k-2]
    rho=pari.Mod(x,pol)
    for j in range(0,J):
        beta=seq[2*j-1]+seq[2*j]*rho
        ok,n=R.box_indecomposable(O,beta)
        print(j, ok, n, int(pari.norm(beta)))
a=int(sys.argv[1]); b=int(sys.argv[2]); J=int(sys.argv[3])
run(a,b,J)
