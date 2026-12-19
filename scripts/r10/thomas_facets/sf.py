import sys
sys.path.insert(0,__import__("os").environ.get("SAILS_PATH", __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "..", "sails")))
from sails.compute import compute_field
for a in map(int,sys.argv[1:]):
    b=2*a+3
    res=compute_field([-1,a*b,-(a+b),1],tp_only=True)
    O=res.orthants[0]
    print("a",a,"tpfu",[res.K.elt_str(u) for u in res.K.tpfu])
    for verts,d,vol in res.facet_rows(O):
        print(" d",d,"vol",vol,"verts",verts)
