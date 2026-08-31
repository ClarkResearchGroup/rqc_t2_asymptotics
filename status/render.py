import json, sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
S=json.load(open('status/status.json'))
NOT=S['notions']; FAM=S['families']
C={'done':'#4a7c2f','partial':'#b02020','no':'#b02020','stuck':'#6a3d9a',None:'#d9d9d9'}
rows=[('data',n) for n in NOT]+[('form',n) for n in NOT]+[('writeup',n) for n in NOT]+[('plots',None),('theory',None),('audited',None)]
fig,ax=plt.subplots(figsize=(9.2,12.0))
for j,f in enumerate(FAM):
    d=S.get(f)
    for i,(sec,n) in enumerate(rows):
        y=len(rows)-1-i
        if d is None: col,txt=C[None],''
        else:
            v=d[sec][n] if n else d[sec]
            if sec=='data':
                mx,ok = v
                # INVARIANT: convergence is a judgement made FROM a plot, so a data
                # cell cannot be green while this family's plots cell is not.
                if ok and d['plots']!='done': ok=False
                col = C['done'] if ok else (C['partial'] if mx else C[None])
                # The number is how far we have data we can TRUST for this
                # notion -- i.e. capped at the range over which the value is
                # identified with the notion.  Running a chain to n=4096 and
                # not knowing whether it returns the notion there is not a
                # computation banked: it is a computation still to do.  So the
                # further reach is NOT shown; it would read as progress.
                idt = (S.get('identified_to', {}).get(f, {}) or {}).get(n)
                if idt and mx:
                    mx = min(mx, idt[0])
                txt = str(mx) if mx else ''
            else:
                col=C.get(v,C[None]); txt=''
        ax.add_patch(Rectangle((j,y),1,1,facecolor=col,edgecolor='white',lw=1.5))
        if txt: ax.text(j+.5,y+.5,txt,ha='center',va='center',color='white',fontsize=8.5,weight='bold')
lab=[f'data  ·  {n}' for n in NOT]+[f'form  ·  {n}' for n in NOT]+[f'writeup  ·  {n}' for n in NOT]+['PLOTS in writeup','THEORY in writeup','AUDITED (Adam)']
ax.set_yticks([len(rows)-1-i+.5 for i in range(len(rows))]); ax.set_yticklabels(lab,fontsize=8)
ax.set_xticks([j+.5 for j in range(len(FAM))]); ax.set_xticklabels(FAM,rotation=35,ha='right',fontsize=9)
ax.set_xlim(0,len(FAM)); ax.set_ylim(0,len(rows)); ax.invert_yaxis(); ax.invert_yaxis()
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0)
for k,y in (('data',len(NOT)*2),('form',len(NOT)),('writeup',0)): pass
ax.axhline(len(rows)-len(NOT),color='k',lw=1.2); ax.axhline(len(rows)-2*len(NOT),color='k',lw=1.2)
ax.axhline(3,color='k',lw=1.2)
h=[Rectangle((0,0),1,1,facecolor=C['done']),Rectangle((0,0),1,1,facecolor=C['partial']),
   Rectangle((0,0),1,1,facecolor=C['stuck']),Rectangle((0,0),1,1,facecolor=C[None])]
ax.legend(h,['complete','incomplete','stuck','NOT YET INVENTORIED'],loc='upper center',
          bbox_to_anchor=(.5,-.06),ncol=4,fontsize=8.5,frameon=False)
ax.set_title('Project status — numbers in the data block are max $n$\n'
             'the number is how far we have data we can TRUST for this notion -- computed AND identified with it\ndata green also requires plots green, since convergence is judged FROM a plot',fontsize=11)
fig.tight_layout(); fig.savefig('status/status.png',dpi=160,bbox_inches='tight'); print('wrote status/status.png')
