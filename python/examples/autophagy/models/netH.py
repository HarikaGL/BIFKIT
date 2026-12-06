"""Network diagram of Model H (activation / inhibition arrows). Writes python/figures/autophagy/netH/netH.png.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))   # the python/ folder (it holds the bifkit folder)
import bifkit as bk
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, os
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({'font.size':13,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans','axes.titlesize':13,'legend.frameon':False})
G='#1F5F3F'; R='#C0392B'
colA={'NRF2':'#e67e22','mRNA':'#999999','AMPK':'#1f9bd6','mTOR':'#d62728','AUTA':'#2e9e4f','DEATH':'#1b1b1b'}
nm=['NRF2','mRNA','AMPK','mTOR','AUTA','DEATH']
def net(fname,nodes,edges,size=(7.2,4.6),xlim=(-0.4,10.4),ylim=(0,6.4)):
    fig,ax=plt.subplots(figsize=size); ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.axis('off')
    for k,(x,y,lab,c) in nodes.items():
        w=0.2*max(len(max(lab.split('\n'),key=len)),4)+0.7; hgt=0.85 if '\n' not in lab else 1.15
        ax.add_patch(FancyBboxPatch((x-w/2,y-hgt/2),w,hgt,boxstyle='round,pad=0.02,rounding_size=0.18',fc=c,ec='none',zorder=3))
        ax.text(x,y,lab,ha='center',va='center',color='white',fontsize=13,fontweight='bold',zorder=4)
        nodes[k]=(x,y,lab,c,w,hgt)
    for e in edges:
        a,b,typ=e[:3]; rad=e[3] if len(e)>3 else 0.0; ls=e[4] if len(e)>4 else '-'
        xa,ya,_,_,wa,ha=nodes[a]; xb,yb,_,_,wb,hb=nodes[b]
        dx,dy=xb-xa,yb-ya; L=np.hypot(dx,dy); ux,uy=dx/L,dy/L
        def edgept(x,y,w,h,ux,uy):
            tx=(w/2+0.12)/abs(ux) if abs(ux)>1e-9 else 1e9; ty=(h/2+0.12)/abs(uy) if abs(uy)>1e-9 else 1e9; t=min(tx,ty); return x+ux*t,y+uy*t
        p0=edgept(xa,ya,wa,ha,ux,uy); p1=edgept(xb,yb,wb,hb,-ux,-uy)
        col=G if typ=='+' else R
        st='-|>,head_length=7,head_width=4' if typ=='+' else '|-|,widthA=0,widthB=5'
        ax.add_patch(FancyArrowPatch(p0,p1,arrowstyle=st,connectionstyle='arc3,rad=%g'%rad,color=col,lw=3,ls=ls,zorder=2,mutation_scale=1.6,shrinkA=0,shrinkB=0))
    ax.plot([],[],color=G,lw=3,label='activation'); ax.plot([],[],color=R,lw=3,label='inhibition')
    ax.legend(loc='lower left',fontsize=13,ncol=2,bbox_to_anchor=(0,-0.04))
    fig.tight_layout(pad=0.2); fig.savefig(fname,dpi=500)
K='#4a4a4a'

import matplotlib.pyplot as plt
net(bk.example('autophagy', 'netH').file('figures', 'netH.png'),
 {'S':(0.9,5.6,'stress\n(STARV)',K),'A':(3.6,5.6,'AMPK-P','#1f7fb5'),'X':(7.4,5.6,'Prot (H2) /\nULK1-P,PP,PPP (H3)','#b9770e'),
  'T':(3.6,1.4,'mTORC1','#b03a2e'),'U':(7.4,1.4,'ULK1 (active)','#1F5F3F'),'G':(10.6,1.4,'ATG','#7d3c98'),'Rp':(0.9,1.4,'rapamycin\n(mTORT)',K)},
 [('S','A','+'),('A','X','+'),('X','U','+'),('A','U','+',0.0,'--'),('U','A','-',-0.28),('A','T','-',-0.15),('T','A','-',-0.15),('U','T','-',-0.3),('T','U','-',-0.3),
  ('U','G','+'),('T','G','-',0.42),('Rp','T','-')],
 size=(8.4,4.6), xlim=(-0.6,12.2), ylim=(-0.6,6.5))
