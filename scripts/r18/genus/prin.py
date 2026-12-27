import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0, (_R + '/scripts')); sys.path.insert(0, '.')
from r3_tools import cf_sqrt, indec_data, Sieve, _is_prime, nu_distribution, field
from pp import ideal_counts
for p in map(int, sys.argv[1:]):
    sv = Sieve(4*p)
    rec = field(p, sv, need_reps=True)
    nu = nu_distribution(p, rec, sv)
    ind = indec_data(p); disc=-8*p; cache={}
    m = sum(2 for (j,t,N) in ind if (1,0,2*p) in ideal_counts(N, sv.factor(N), disc, cache))
    sq = sum(1 for (j,t,N) in ind if int(N**0.5+0.5)**2 == N)
    print(p, 'nu(prin)=', nu.get((1,0,2*p),0), 'nu*=', max(nu.values()), 'm(prin)=', m, '#orbits square norm', sq, 'kappa', rec['kappa'], 'iota', rec['iota'])
