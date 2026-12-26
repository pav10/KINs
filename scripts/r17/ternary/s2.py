from gen import *
from edgemodel import field
import itertools, sys
D=int(sys.argv[1])
f=field(D)
for e in f['edges']: print(e['al'],e['mu'],e['u'],e['Q'])
print('eps',f['eps'],f['Ne'])
