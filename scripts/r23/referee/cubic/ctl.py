src=open('myver.py').read().split("W = [((0")[0]
exec(src)
for e in (2*gam, gam*(1+psi)+gam, Q(Y+2,Y+3)):
    print('control', p.lift(e), 'tp', tp(e), 'box points/decomps', [len(t) if isinstance(t,list) else t for t in indec_box(e)])
