import json, sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
S=json.load(open('status/status.json'))
NOT=S['notions']; FAM=S['families']
# RULE (2026-10-20): a form lettered C is complete (green); a form lettered F
# (fitted or measured constant) is NOT complete -- it draws yellow (ripe) or red,
# never green, and keeps AUDITED from turning ripe.  Enforced here, not in the JSON.
for _f in FAM:
    _d = S.get(_f)
    for _n, _l in ((S.get('form_status', {}).get(_f, {}) or {}).items()):
        if _d and _l == 'F' and _d['form'].get(_n) == 'done':
            _d['form'][_n] = 'partial'
C={'done':'#4a7c2f','partial':'#b02020','no':'#b02020','stuck':'#6a3d9a',None:'#d9d9d9'}
C['ripe']='#d4a017'          # yellow: not done, but nothing is blocking it

def ripe(d, sec, n):
    """No missing prerequisite -- someone could start this cell today.

    The rules are here and not scattered through the renderer so they can be
    argued with.  A cell is ripe only if it is NOT already done and NOT stuck:
    `stuck` means a named obstruction, which is the opposite of ripe.
      writeup  <- the form exists to write down
      data     <- the plot exists to judge convergence FROM (the standing
                  invariant), and some data has been computed
      form     <- there is data to fit a form to
      plots    <- there is at least one form to plot
      audited  <- every other cell in the column is green
    """
    if sec == 'data':
        mx, ok = d['data'][n]
        return (not ok) and d['plots'] == 'done' and bool(mx)
    v = d[sec][n] if n else d[sec]
    if v in ('done', 'stuck'):
        return False
    if sec == 'writeup':
        return d['form'][n] == 'done'
    if sec == 'form':
        return bool(d['data'][n][0])
    if sec == 'plots':
        # ALL the forms, not any.  A plots cell is one artefact covering the
        # whole column, so a family with some forms missing can at best make
        # SOME of its plots -- which is not the cell being ripe, it is the cell
        # being blocked on the forms that are not there yet.  (`any` was the
        # first rule here and it turned three columns yellow that cannot
        # actually be finished.)
        return all(x == 'done' for x in d['form'].values())
    if sec == 'audited':
        return (all(x == 'done' for x in d['form'].values())
                and all(x == 'done' for x in d['writeup'].values())
                and all(v2[1] for v2 in d['data'].values())
                and d['plots'] == 'done' and d['theory'] == 'done')
    return False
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
                col = (C['done'] if ok else
                       (C['ripe'] if ripe(d, 'data', n) else
                        (C['partial'] if mx else C[None])))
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
                col = C['ripe'] if ripe(d, sec, n) else C.get(v, C[None])
                # epistemic status of a boxed form (E/D/I/F/C), when annotated
                txt = ((S.get('form_status', {}).get(f, {}) or {}).get(n, '')
                       if sec == 'form' else '')
        # '*' = best-guess call where "done" is ambiguous; reason in status.json 'unsure'
        if d is not None and ((sec+':'+n) if n else sec) in (S.get('unsure', {}).get(f, {}) or {}):
            txt += '*'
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
h=[Rectangle((0,0),1,1,facecolor=C['done']),Rectangle((0,0),1,1,facecolor=C['ripe']),
   Rectangle((0,0),1,1,facecolor=C['partial']),Rectangle((0,0),1,1,facecolor=C['stuck']),
   Rectangle((0,0),1,1,facecolor=C[None])]
ax.legend(h,['complete','RIPE - nothing blocking it','blocked on a prerequisite',
             'stuck','NOT YET INVENTORIED'],loc='upper center',
          bbox_to_anchor=(.5,-.105),ncol=5,fontsize=8.5,frameon=False)
ax.text(.5,-.165,'letter on a FORM cell: E exact numerics, no closed form  |  D derived / cited theorem  |  I imported + checked here\n'
        'F fitted or measured constant (NOT complete: yellow)  |  C conditional on a named assumption (complete: green)  |  blank = not annotated\n'
        '* = best guess where "done" is ambiguous (reason in status.json, "unsure")',
        transform=ax.transAxes,ha='center',va='top',fontsize=7.5)
ax.set_title('Project status — numbers in the data block are max $n$\n'
             'the number is how far we have data we can TRUST for this notion -- computed AND identified with it\ndata green also requires plots green, since convergence is judged FROM a plot',fontsize=11)
fig.tight_layout(); fig.savefig('status/status.png',dpi=160,bbox_inches='tight'); print('wrote status/status.png')
