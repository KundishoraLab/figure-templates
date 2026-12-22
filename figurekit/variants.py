"""Optional styles used by multiple projects, independent of panel letters."""
import numpy as np
from matplotlib.lines import Line2D
from ._paper import number

def scatter_groups(g,a,grouped):
    o=g.opts
    if '' in grouped:raise ValueError('Grouped scatter requires a group column')
    pal=o['palette']
    handles=[]
    for i,(name,rows) in enumerate(grouped.items()):
        x,y=np.array([[number(r,'x'),number(r,'y')] for r in rows]).T
        col=pal[i%len(pal)]
        a.scatter(x,y,s=(o['marker_size']*g.unit)**2,lw=.72*g.unit,
                  edgecolor='#252729',facecolor=col,alpha=o['opacity'])
        if o['density'] and len(rows)>4:
            draw_density(g,a,x,y,col)
        handles.append(Line2D([],[],color=col,lw=3.8*g.unit,label=name))
    if o['legend']:a.legend(handles=handles,loc='lower left',frameon=False,fontsize=g.font*.83,
                             handlelength=1.4,borderaxespad=.2,labelspacing=.28)

def draw_density(g,a,x,y,color):
    """Gaussian kernel estimate on a regular grid, using log x in display space."""
    islog=g.opts['log_x']
    xp=np.log10(x) if islog else x
    if not np.ptp(xp) or not np.ptp(y):return
    bandwidth=g.opts['bandwidth']*len(x)**(-1/6)
    bx,by=xp.std()*bandwidth,y.std()*bandwidth
    xx=np.linspace(xp.min()-bx*2,xp.max()+bx*2,100)
    yy=np.linspace(y.min()-by*2,y.max()+by*2,100)
    z=np.zeros((100,100))
    for i in range(0,len(y),400):
        wx=np.exp(-.5*((xx[:,None]-xp[i:i+400])/bx)**2)
        wy=np.exp(-.5*((yy[:,None]-y[i:i+400])/by)**2)
        z+=np.einsum('ij,kj->ik',wy,wx)
    a.contour(10**xx if islog else xx,yy,z,levels=z.max()*np.array([.055,.28,.67]),
              colors=[color],alpha=.85,linewidths=1.25*g.unit)

def four_counts(g,a,x,st):
    labels=g.opts['classes']
    if len(labels)!=2:raise ValueError('classes requires [negative,positive]')
    positions=[[.19,.52],[.81,.91],[.18,.10],[.82,.10]]
    if g.frame:positions=g.frame.spec.get('count_positions',positions)
    counts=[st.count('down'),st.count('up'),
            sum(v<0 and s=='other' for v,s in zip(x,st)),
            sum(v>0 and s=='other' for v,s in zip(x,st))]
    for i,(point,n) in enumerate(zip(positions,counts)):
        title=('Sig. hits' if i<2 else 'Non-Sig. hits')+'\nin '+labels[i%2]+': '+str(n)
        a.text(*point,title,fontsize=g.font,transform=a.transAxes,ha='center',va='center',
               weight='bold' if i==1 else 'normal',clip_on=False)

def compact_boxes(g,a,grouped):
    """Style with tiny points. Source box summaries must be explicit and reference-only."""
    o=g.opts
    summaries=o.get('source_boxes')
    if summaries and g.panel['source']!='reference':
        raise ValueError('source_boxes are reference-only. Use your own observations.')
    for i,(name,rows) in enumerate(grouped.items()):
        v=np.array([number(r,'value') for r in rows])
        stats=summaries[name] if summaries else None
        options=dict(positions=[i],widths=o['box_width'],patch_artist=True,manage_ticks=False,
                     showfliers=not o['points'],boxprops=dict(facecolor=o['palette'][i%len(o['palette'])],
                     edgecolor='#4f5053',lw=g.unit*.75),whiskerprops=dict(color='#777777',lw=g.unit),
                     medianprops=dict(color='#555555',lw=g.unit),capprops=dict(lw=g.unit,color='#555555'))
        if stats:
            a.bxp([{**stats,'fliers':[]}],**options)
        else:a.boxplot([v],**options)
        if o['points']:
            spread=np.random.default_rng(101).uniform(-o['jitter_width'],o['jitter_width'],len(v))
            for j,r in enumerate(rows):
                if r.get('offset'):spread[j]=number(r,'offset')
            a.scatter(i+spread,v,facecolor='#191a1c',edgecolor='none',
                      s=(o['marker_size']*g.unit)**2,zorder=4)
        if o['mean_marker']:
            a.scatter([i],[stats['mean'] if stats else v.mean()],s=(7*g.unit)**2,
                      facecolor='white',edgecolor='black',lw=g.unit*.65,zorder=6)
    a.set_xticks(range(len(grouped)),list(grouped),rotation=o['rotation'])
    a.set_xlim(-.5,len(grouped)-.5)
    a.margins(y=.1)
    g.limits(a)

def line_regions(g,a):
    o=g.opts
    split=o['split_at']
    if split is None:return
    left,right=a.get_xlim()
    if not left<split<right:raise ValueError('split_at must be inside the x axis')
    a.axvspan(left,split,color=o['left_color'],zorder=-2)
    a.axvspan(split,right,color=o['right_color'],zorder=-2)
    a.axvline(split,color='#444444',lw=g.unit*1.6,ls='--')
    a.set_xlim(left,right)
