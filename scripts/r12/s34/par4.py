import json,sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from indec import cf_list
R={}
for f in ['s4_scan.jsonl','s4b_scan.jsonl']:
    for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r11", f)):
        r=json.loads(l); R[r['D']]=r
EX={}
for l in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r12", "s4_exact.jsonl")):
    r=json.loads(l); EX[r['D']]=r
def par(D):
    cf,dl,s=cf_list(D,12)
    return cf[:5]
if __name__=='__main__':
    for D in sorted(EX):
        e=EX[D]
        if e['S'] in map(int,sys.argv[1:]):
            w=R[D]['wit']
            print(D,D%4,'cf',par(D),'u',e['u'],'Q',e['Q'],'S2',e['S2'],'S1',e['S1'],'S',e['S'],'X',w['X'],'C',w['C'],'G0',w['G0'],'k',w['k'])
