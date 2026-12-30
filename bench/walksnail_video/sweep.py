import json, glob, itertools, sys, os
import numpy as np, cv2
from render import pictures, stream, decode
pics=pictures([json.load(open(glob.glob("../../../tmp/walksnail_out/*155902_535*.json")[0]))])
base=[dict(sao=0,cabac_init=1,chroma_qp=1,nref=1), dict(sao=0,cabac_init=0,chroma_qp=0,dbk_override=1,nref=1),
      dict(sao=1,cabac_init=1,lf_across=1,nref=1), dict(sao=0,cabac_init=0,chroma_qp=1,lf_across=1,nref=1)]
res=[]
tmp="../../../tmp/walksnail_render/sw"
for bi,b in enumerate(base):
  for amp,ti,ta,sdh,ts,cq in itertools.product((0,1),(0,1,2),(0,1,2),(0,1),(0,1),(0,1)):
    c=dict(b,amp=amp,thd_inter=ti,thd_intra=ta,sdh=sdh,tskip=ts,cuqp=cq)
    n,err=decode(stream(c,pics),tmp)
    if n==0: res.append((9,bi,c)); continue
    im=cv2.imread(tmp+"_00.png",0).astype(float)
    blk=im[:720//16*16,:1280].reshape(45,16,80,16).std(axis=(1,3))
    score=float(np.mean(blk>6))
    res.append((score,bi,c,len([l for l in err.splitlines() if 'error' in l.lower() or 'invalid' in l.lower()])))
res.sort(key=lambda r:r[0])
for r in res[:12]: print(r)
print("worst", res[-3:])
json.dump([(r[0],r[1],r[2]) for r in res],open("../../../tmp/walksnail_render/sweep.json","w"))
