exec(open('planes.py').read().split('\ndef main(')[0])
for D in [21,22,23,26]:
    fld=field(D); e=fld['edges'][0]
    for X,C,G0,T,Mmu,c in lattices(e):
        r0,r1=coords(fld['th'],QF(D,1,0),e['mu'])
        Th=[[r0*(i==j)+r1*Mmu[i][j] for j in range(4)] for i in range(4)]
        print(D,r0,r1,all(z.denominator==1 for r in Th for z in r), e['mu'], fld['th'], e['t1'], e['t2']); break
