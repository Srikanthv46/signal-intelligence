import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run import *
def decode_frame(R):
    Hall,lab=frame_channels2(R)
    S=np.array([decode_pair(R,Hall,p,(-1,1) if lab[2*p][0]==0 else (1,-1))[0] for p in range(25)])
    llr=frame_llr(S); words,ok,its=banks(llr,GATHER); return words,ok,S
GATHER=np.asarray(json.load(gzip.open(OR+"decoder_tables.json.gz","rt"))["mcs10"]["map"])
if __name__=="__main__":
    D="/Users/srikanth/Documents/modules/spectrum_intelligence/signal-vault-data/captures/2026-12-09/pluto/SWEEP_2bands_5150-5850MHz_WALKSNAIL_Height0m_Distance0m_ControllerDist0m_Gain40dB_BW61.44MHz"
    f=sorted(glob.glob(D+"/*/*.sigmf-data"))[int(sys.argv[1])]; out=sys.argv[2]
    x,fs,fc=load(f); y=baseband(x,fs,5805.0e6+32950-fc)
    payload=bytearray()
    for fi,(g0,c) in enumerate(frames(y)):
        g,_=refine(y,g0); R=rows(y,g,c)
        if R is None: continue
        words,ok,S=decode_frame(R)
        recs=records(words)
        print("frame %d: LDPC %d/192"%(fi,ok.sum()))
        for b in range(4):
            if ok[b].sum()<48: print("  bank %d: %d/48 -> skipped"%(b,ok[b].sum())); continue
            h=recs[b,0,:8]; same=np.all(recs[b,:,:8]==h)
            ln=int.from_bytes(h[1:3].tobytes(),'big'); offs=int.from_bytes(h[3:7].tobytes(),'big')//32
            data=recs[b,:,8:].tobytes()[offs:]
            print("  bank %d: seq %d len %d off %d end 0x%02x same %s pad0 %s"%(b,h[0],ln,offs,h[7],same,not any(data[ln:])))
            payload+=data[:ln]
    open(out,"wb").write(payload); print("bytes",len(payload))
