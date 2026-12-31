import sys
sys.argv=['anal.py','5','2']
exec(open('anal.py').read())
rd=pari.rnfdisc(pari.nfinit(pari('h')), pari('x^2-5'))
fa=pari.idealfactor(bnf, rd[0])
print('rel disc E/K primes (N P, e):',[(int(pari.idealnorm(bnf,fa[0][i])),int(fa[1][i])) for i in range(len(fa[0]))])
