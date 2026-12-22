"""Optional volcano headers and hit labels. Statistics come only from supplied rows."""
import numpy as np
from matplotlib.colors import to_rgb, to_hex
from matplotlib.patches import Polygon

def header(g,a,x,states):
    o=g.opts
    if not o['counts']:return
    for key,side,word,sign in [('down',.23,'lower',-1),('up',.77,'higher',1)]:
        c=o[key]
        y=o['header_y']
        # The arrow stays next to the text as the panel is resized.
        if o['count_arrows']:
            center=side+(.18 if sign<0 else -.18)
            verts=[(-.013,-.040),(.013,-.040),(.013,.000),(.028,.000),
                   (0,.041),(-.028,.000),(-.013,.000)]
            pts=[(center+xx,y+sign*yy) for xx,yy in verts]
            a.add_patch(Polygon(pts,transform=a.transAxes,fc=c,ec='none',zorder=7,clip_on=False))
        prefix=('in '+o['condition']+': ') if o['condition'] else 'n = '
        a.text(side,y,'Sig. '+word+'\n'+prefix+str(states.count(key)),
               transform=a.transAxes,ha='center',va='center',fontsize=g.font*o['count_size'],
               weight='bold',color=c,zorder=7,clip_on=False)
        if o['show_four']:
            n=sum(s=='other' and v*sign>0 for v,s in zip(x,states))
            a.text(.035 if sign<0 else .965,.035,'Non-sig. '+word+'\nn = '+str(n),
                   ha='left' if sign<0 else 'right',va='bottom',transform=a.transAxes,
                   fontsize=g.font*.82*o['count_size'],color=c,zorder=7,
                   bbox=dict(fc='white',alpha=.86,ec='none',pad=1*g.unit))

def hits(g,a,x,y,states):
    """Select optional named hits, keep explicit labels and avoid overwriting input."""
    o=g.opts
    limit=o['top_labels']
    if int(limit)!=limit:raise ValueError('top_labels needs an integer per direction')
    rows=[dict(r) for r in g.rows]
    for k in ('down','up'):
        ids=[i for i,r in enumerate(rows) if states[i]==k and r.get('name') and not r.get('label')]
        for i in sorted(ids,key=lambda i:(-y[i],-abs(x[i]),i))[:int(limit)]:
            rows[i]['label']=rows[i]['name']
    xl,xr=a.get_xlim()
    yl,yr=a.get_ylim()
    # Place labels in side columns, ranked by height to reduce crossing.
    for isleft in (True,False):
        ids=[]
        for i,r in enumerate(rows):
            if not r.get('label') or (x[i]<0)!=isleft:continue
            if o['tint_boxes'] and not r.get('box'):
                r['box']=to_hex(.84+.16*np.array(to_rgb(o[states[i]])))
            if r.get('label_x') or r.get('label_y'):continue
            ids.append(i)
        if o['label_layout']!='rails' or not ids:continue
        ids.sort(key=lambda i:(-y[i],i))
        step=min(.115,.60/max(len(ids)-1,1))
        for j,i in enumerate(ids):
            rows[i].update(label_x=str(xl+(.137 if isleft else .863)*(xr-xl)),
                           label_y=str(yl+(.81-step*j)*(yr-yl)))
    return rows
