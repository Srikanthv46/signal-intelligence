import sys
import itertools, math
from hevc import *
b=open(sys.argv[1],"rb").read()
S=[unescape(n[2:]) for n in nals(b[b.find(b'\x00\x00\x01'):])]
def tryparse(raw, c):
    r=BR(raw); r.u(1); r.ue(); r.u(10); st=r.ue()
    if st>2: return None
    poc=r.u(c['poc'])
    if c['num_st']==0 or True:
        f=r.u(1)
        if f:
            if c['num_st']==0: return None
            if c['num_st']>1: idx=r.u(math.ceil(math.log2(c['num_st'])))
            else: idx=0
            rps=('sps',idx)
        else:
            if c['num_st']>0 and r.u(1): return None   # inter rps in slice: skip
            a=r.ue(); bb=r.ue()
            if a>4 or bb>4: return None
            v=[]
            for _ in range(a+bb): v.append((r.ue(),r.u(1)))
            rps=('own',a,bb,tuple(v))
    nlt=0
    if c['lt']:
        nlt=r.ue()
        if nlt>2: return None
        for _ in range(nlt):
            r.u(c['poc']); r.u(1)
            if r.u(1): r.ue()
    tm=r.u(1) if c['tmvp'] else 0
    sao=0
    if c['sao']: sao=r.u(1)|r.u(1)
    nl0=None
    if st in (0,1):
        if r.u(1):
            nl0=r.ue(); 
            if st==0: r.ue()
        if st==0: r.u(1)
        if c['cabac_init']: r.u(1)
        if tm and (nl0 or 0)>0: r.ue()
        mm=r.ue()
        if mm>4: return None
    qpd=r.se()
    if abs(qpd)>20: return None
    if c['chroma_qp']: r.se(); r.se()
    dis=0
    if c['dbk_override']:
        if r.u(1):
            dis=r.u(1)
            if not dis: r.se(); r.se()
    if c['lf_across'] and (sao or not dis): r.u(1)
    if c['wpp']:
        k=r.ue()
        if k>40: return None
        if k: L=r.ue()+1; [r.u(L) for _ in range(k)]
    if c['hdr_ext']:
        e=r.ue()
        if e>8: return None
        [r.u(8) for _ in range(e)]
    if r.u(1)!=1: return None
    while r.p%8:
        if r.u(1): return None
    return (st,poc,rps,nlt,tm,sao,nl0)
keys=dict(poc=range(4,17),num_st=range(0,5),lt=(0,1),tmvp=(0,1),sao=(0,1),cabac_init=(0,1),chroma_qp=(0,1),dbk_override=(0,1),lf_across=(0,1),wpp=(0,1),hdr_ext=(0,1))
hits=[]
for vals in itertools.product(*keys.values()):
    c=dict(zip(keys,vals))
    res=[tryparse(raw,c) for raw in S]
    if any(x is None for x in res): continue
    # consistency within picture (frame 0 = first 5, frame 2 = last 4): same poc, same rps
    g1,g2=res[:5],res[5:]
    if len({(x[1],x[2]) for x in g1})!=1 or len({(x[1],x[2]) for x in g2})!=1: continue
    hits.append((c,res[0],res[5]))
print(len(hits))
for h in hits[:30]: print(h)
