import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run2 import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
D="/Users/srikanth/Documents/modules/spectrum_intelligence/signal-vault-data/captures/2026-12-09/pluto/SWEEP_2bands_5150-5850MHz_WALKSNAIL_Height0m_Distance0m_ControllerDist0m_Gain40dB_BW61.44MHz"
f=sorted(glob.glob(D+"/*/*.sigmf-data"))[46]
x,fs,fc=load(f); y=baseband(x,fs,5805.0e6+32950-fc)
g0,c=frames(y)[0]; g,_=refine(y,g0); R=rows(y,g,c)
Hall,lab=frame_channels2(R)
S=np.array([decode_pair(R,Hall,p,(-1,1) if lab[2*p][0]==0 else (1,-1))[0] for p in range(25)])
z=S[1:].ravel(); z=z/np.sqrt(np.mean(abs(z)**2))
hdr=S[0].ravel(); hdr=hdr/np.sqrt(np.mean(abs(hdr)**2))
fig,ax=plt.subplots(1,3,figsize=(17,5.6),gridspec_kw=dict(width_ratios=[1,1,1.7]))
ax[0].hexbin(hdr.real,hdr.imag,gridsize=80,bins='log',cmap='viridis',extent=(-1.8,1.8,-1.8,1.8)); ax[0].set_title("Header symbols (BPSK)"); ax[0].set_aspect('equal')
ax[1].hexbin(z.real,z.imag,gridsize=110,bins='log',cmap='viridis',extent=(-1.5,1.5,-1.5,1.5)); ax[1].set_title("Payload: 64-QAM after 1-RX Alamouti\n(73,728 cells, frame 0)"); ax[1].set_aspect('equal')
a=ax[2]; a.add_patch(Rectangle((0,0),1280,720,fc='#dddddd',ec='k'))
for r0,cl,lbl in (((3,4,5,6,7),'#1f77b4','frame 0 slices (POC A)'),((2,3,4,5),'#ff7f0e','frame 2 slices (POC B)')):
    for i,rw in enumerate(r0):
        a.add_patch(Rectangle((0 if cl=='#1f77b4' else 640,720-(rw+1)*32),640,32,fc=cl,alpha=.8,label=lbl if i==0 else None))
a.set_xlim(0,1280); a.set_ylim(0,720); a.set_aspect('equal'); a.legend(loc='lower right')
a.set_title("Where the decoded H.265 slices land in a 1280x720 picture\n(each slice = one 32-pixel CTB row; left/right halves only to separate the two frames)")
a.set_yticks([720-32*k for k in range(0,23,2)]); a.set_yticklabels([str(k) for k in range(0,23,2)]); a.set_ylabel("CTB row")
plt.suptitle("Walksnail 5805 MHz, snapshot 155902_535: frames 0 and 2 decoded (LDPC 192/192 each, records seq 127-130 and 135-138, 50,506 H.265 bytes)")
plt.tight_layout(); plt.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)),"walksnail_frame0.png"),dpi=90)
