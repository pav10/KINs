from lib import *
def frameG(d, i, ip, m, j=1):
    al, mu = d['al'](j), d['mu'](j); D = al.D
    return [[al + mu*i, mu*m], [mu*m, al + mu*ip]]
