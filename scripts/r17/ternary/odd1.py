from base import *
from edgemodel import field
from flist import cf_period
from indec import cf_list
for D in (41,58,73,89,97,106,113,1061,2141):
    f=field(D); cf=cf_period(D)
    print(D, 's',f['s'],'Ne',f['Ne'],'cf',cf, [(e['u'],e['Q']) for e in f['edges']])
