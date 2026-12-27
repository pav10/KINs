for a in "$@"; do python3 -c "
import sys; sys.path.insert(0,'$(cd "$(dirname "$0")"/../../r15/thomas && pwd)')
import domx, json, time
a=$a
if domx.good(a):
  t=time.time(); P,cf,st=domx.enumerate_pairs(a); print(a,st,time.time()-t,flush=True)
  json.dump(dict(pairs=P,configs=cf,stats=st),open('pairsx_%d.json'%a,'w'))
"; done
