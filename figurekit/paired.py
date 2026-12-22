"""Two adjacent series per category. Pairing is visual, not a statistical test."""
import numpy as np
from matplotlib.lines import Line2D
from ._paper import number, jitter

def comparisons(g,a,positions):
    """Match endpoints by [group, series]. Heights use fractions of the axes."""
    entries=list(g.opts['brackets'])
    slots=g.opts['bracket_slots']
    labels=g.opts['slot_labels']
    if labels:
        keys=list(positions)
        if not slots or len(keys)!=slots['n_bars'] or len(labels)!=len(slots['links']):
            raise ValueError('slot_labels needs one string per saved link and the original bar count')
        for link,label in zip(slots['links'],labels):
            if not isinstance(label,str):raise ValueError('Use a string for each comparison label')
            if label:entries.append({**link,'text':label,'left':keys[link['left']],'right':keys[link['right']]})
    for c in entries:
        key=lambda k:(k,) if isinstance(k,str) else tuple(k)
        x0=positions[key(c['left'])]+float(c.get('dx_left',0))
        x1=positions[key(c['right'])]+float(c.get('dx_right',0))
        y=number(c,'height')
        left=float(c.get('foot_left',y))
        right=float(c.get('foot_right',y))
        if not (x0<x1 and left<=y and right<=y):raise ValueError('Invalid bracket geometry')
        if g.opts['orientation']=='horizontal':
            trans=a.get_yaxis_transform()
            a.plot([left,y,y,right],[x0,x0,x1,x1],transform=trans,lw=1.35*g.unit,
                   clip_on=False,color='#18191b',zorder=8)
            a.annotate(c.get('text',''),(y,(x0+x1)/2),xycoords=trans,
                       xytext=(4*g.unit,float(c.get('text_shift',0))*g.unit),
                       textcoords='offset points',ha='left',va='center',annotation_clip=False,
                       fontsize=g.font*g.opts['bracket_size'],zorder=9)
            continue
        trans=a.get_xaxis_transform()
        a.plot([x0,x0,x1,x1],[left,y,y,right],lw=1.35*g.unit,color='#18191b',
               transform=trans,clip_on=False,solid_capstyle='butt',zorder=8)
        a.annotate(c.get('text',''),((x0+x1)/2,y),xycoords=trans,
                   xytext=(float(c.get('text_shift',0))*g.unit,1.5*g.unit),
                   textcoords='offset points',ha='center',va='bottom',annotation_clip=False,
                   fontsize=g.font*g.opts['bracket_size'],zorder=9)

def _break(g,a):
    """Mark an estimated source display discontinuity; never apply it to new values."""
    gap=g.opts['source_gap']
    if not gap:return
    if g.panel['source']!='reference':raise ValueError('source_gap is a reference-only axis break')
    l,h=gap
    if not l<h:raise ValueError('Invalid source gap')
    def forward(x):return x-.7*np.clip(x-l,0,h-l)
    def inverse(x):return x+(7/3)*np.clip(x-l,0,.3*(h-l))
    a.set_yscale('function',functions=(forward,inverse))
    a.axhspan(l,h,facecolor='white',lw=0,zorder=6)
    for y in [l,h]:
        a.plot([-.025,.025],[y+.30,y-.30],transform=a.get_yaxis_transform(),
               color='black',linewidth=.8*g.unit,clip_on=False,zorder=7)

def paired_bars(g):
    a=g.plot(.16,.23,.78,.49)
    o=g.opts
    table={}
    for r in g.rows:
        k,s=r.get('group'),r.get('series')
        if not k or not s:raise ValueError('Paired bars need group, series, value for every row')
        table.setdefault(k,{}).setdefault(s,[]).append(r)
    if any(len(v)!=2 for v in table.values()):
        raise ValueError('Paired bars need exactly two series per group')
    labels=list(next(iter(table.values())))
    if o['pair_ticks']=='group' and any(set(sub)!=set(labels) for sub in table.values()):
        raise ValueError('Group ticks require the same two series across groups')
    if o['pair_ticks']=='series' and any(labels[0] not in sub for sub in table.values()):
        raise ValueError('Series ticks require a common control in every group')
    _break(g,a)
    n=len(table)
    pitch=o['pair_spacing']
    palette=o['palette']
    width=o['pair_width']
    if width>min(pitch,1-pitch):raise ValueError('Reduce pair_width to prevent overlapping bars')
    a.set_xlim(-.5,n-.5)
    collections=[]
    locations={}
    for i,(group,sub) in enumerate(table.items()):
        for j,s in enumerate([labels[0],next(k for k in sub if k!=labels[0])]):
            samples=sub[s]
            v=np.array([number(r,'value') for r in samples])
            x=i+(j-.5)*pitch
            locations[group,s]=x
            a.bar(x,v.mean(),width=width,color=palette[i%len(palette)] if j else o['first_fill'],
                  edgecolor='black',lw=1.28*g.unit)
            if o['error']!='none' and len(v)>1:
                e=v.std(ddof=1)/(np.sqrt(len(v)) if o['error']=='sem' else 1)
                if e:a.errorbar(x,v.mean(),e,fmt='none',ecolor='#18181b',lw=1.25*g.unit,
                                capsize=5.7*g.unit,capthick=1.25*g.unit,zorder=3)
            a.update_datalim(np.column_stack([np.full(len(v),x),v]))
            collections.append((x,j,samples,v))
    a.autoscale_view(scalex=False)
    a.margins(y=.16)
    g.limits(a)
    if o['points']:
        # Packing uses physical figure units. Offset values use group spacing as 1.
        fw,fh=g.fig.get_size_inches()
        pos=a.get_position()
        dx=pos.width*fw*72/(g.unit*n)
        dy=pos.height*fh*72/g.unit
        for x,j,samples,v in collections:
            size=o['marker_size']
            offset=(np.array(jitter(v,size+1,np.ptp(a.get_ylim()),dy,dx*width*.39))/dx
                    if len(v)<90 else np.random.default_rng(10).uniform(-width*.4,width*.4,len(v)))
            for i,r in enumerate(samples):
                if r.get('offset'):offset[i]=number(r,'offset')
            mask=(v>=a.get_ylim()[0])&(v<=a.get_ylim()[1])
            a.scatter(x+offset[mask],v[mask],s=(size*g.unit)**2,
                      marker='s' if j else 'o',edgecolor='black' if j else o['control_ink'],
                      facecolor=o['second_fill'] if j else 'white',linewidth=1.36*g.unit,
                      zorder=5,clip_on=False)
    ticks,words=(list(locations.values()),[s for _,s in locations]) if o['pair_ticks']=='series' else (range(n),list(table))
    if o['pair_base']:
        for i in range(n):
            a.plot([i-.36,i-.36,i+.36,i+.36],[-.033,-.052,-.052,-.033],
                   transform=a.get_xaxis_transform(),clip_on=False,color='black',lw=1.4*g.unit)
    rot=o['rotation']
    a.set_xticks(ticks,words,rotation=rot,ha='right' if rot>0 else 'left' if rot<0 else 'center')
    if o['pair_ticks']=='group' and o['legend']:
        at=g.frame.spec.get('legend_at') if g.frame else None
        if at:
            for j,(pt,title) in enumerate(zip(at,labels)):
                x,y=pt
                g.frame.shape('rect' if j else 'ellipse',[x-7,y-7,14,14],'white','#112446' if j else '#151515',2.2)
                g.frame.text(x+17,y,title,g.frame.spec.get('legend_size',18.3),ha='left')
        else:
            symbols=[Line2D([],[],marker=k,ls='none',ms=g.font*.82,mec='black',mfc='white',mew=g.unit)
                     for k in ('o','s')]
            a.legend(symbols,labels,loc='lower center',bbox_to_anchor=(.50,1.05),
                     frameon=False,fontsize=g.font,ncol=2)
    comparisons(g,a,locations)

def outlined(g):
    """Single-series bars or horizontal pairs with the same comparison vocabulary."""
    o=g.opts
    horizontal=o['orientation']=='horizontal'
    a=g.plot(*((.36,.16,.52,.57) if horizontal else (.18,.22,.75,.51)))
    data={}
    for r in g.rows:
        group=r.get('group')
        series=r.get('series') if o['paired'] else group
        if not group or not series:raise ValueError('Missing bar group or series')
        data.setdefault(group,{}).setdefault(series,[]).append(r)
    control=next(iter(next(iter(data.values()))))
    positions={}
    ticks=[]
    words=[]
    n=len(data)
    spacing=o['pair_spacing']
    width=o['pair_width'] if o['paired'] else o['single_width']
    if o['paired'] and width>min(spacing,1-spacing):
        raise ValueError('Reduce pair_width to prevent overlapping bars')
    def color(option,i,default):
        cs=o.get(option)
        return cs[i%len(cs)] if cs else default
    for i,(group,series) in enumerate(data.items()):
        if o['paired'] and (len(series)!=2 or control not in series):
            raise ValueError('Horizontal pairs need exactly two series and a common control')
        names=sorted(series,key=lambda k:k!=control)
        for j,k in enumerate(names):
            rows=series[k]
            vals=np.array([number(r,'value') for r in rows])
            loc=i+((j-.5)*spacing if o['paired'] else 0)
            positions[(group,k) if o['paired'] else (group,)]=loc
            ticks.append(loc)
            words.append(k if (o['pair_ticks']=='series' or not o['paired']) else group+' · '+k)
            ctrl=o['paired'] and j==0
            fill=o['first_fill'] if ctrl else color('palette',i,'#dedede')
            kw=dict(color=fill,edgecolor='#171717',lw=1.7*g.unit)
            if horizontal:a.barh(loc,vals.mean(),height=width,**kw)
            else:a.bar(loc,vals.mean(),width,**kw)
            if o['error']!='none' and len(vals)>1:
                e=vals.std(ddof=1)/(np.sqrt(len(vals)) if o['error']=='sem' else 1)
                args=(vals.mean(),loc) if horizontal else (loc,vals.mean())
                a.errorbar(*args,**({'xerr':e} if horizontal else {'yerr':e}),
                           fmt='none',capsize=9*g.unit,lw=1.7*g.unit,capthick=1.7*g.unit,
                           ecolor='#171717',zorder=3)
            if o['points']:
                size=o['marker_size']
                # Spread close values across the width of each bar.
                a_len=(a.get_position().height*g.fig.get_figheight() if horizontal else
                       a.get_position().width*g.fig.get_figwidth())*72/g.unit/n
                vspan=max(np.max(np.abs(vals)),1.e-12)*1.25
                offset=(np.array(jitter(vals,size+1,vspan,180,a_len*width*.41))/a_len
                        if len(vals)<90 else np.random.default_rng(22).uniform(-width*.4,width*.4,len(vals)))
                for t,row in enumerate(rows):
                    if row.get('offset'):offset[t]=number(row,'offset')
                args=(vals,loc+offset) if horizontal else (loc+offset,vals)
                ink=color('point_fills',i,'#ffffff')
                a.scatter(*args,facecolor='white' if ctrl else ink,
                          edgecolor=ink if ctrl and o['point_fills'] else color('point_edges',i,'black'),
                          linewidth=1.6*g.unit,s=(size*g.unit)**2,zorder=5)
    if horizontal:
        a.xaxis.tick_top()
        a.xaxis.set_label_position('top')
        a.set_xlabel(o['ylabel'],fontsize=g.font)
        a.set_ylabel('')
        a.spines['top'].set_visible(True)
        a.spines['bottom'].set_visible(False)
        a.set_yticks(ticks,words)
        a.set_ylim(n-.4,-.6)
        if o['paired'] and o['pair_ticks']=='series' and g.frame and 'pair_left' in g.frame.spec:
            f=g.frame
            x=f.spec['pair_left']
            _,t,_,ht=f.spec['plot']
            dy=ht/(n+.2)
            for i,k in enumerate(data):
                y=t+(i+.6)*dy
                c=color('point_fills',i,'#333333')
                f.text(x-6,y,k,18,ha='right',color=c)
                h=.22*dy
                f.line([[x+6,y-h],[x,y-h],[x,y+h],[x+6,y+h]])
        a.margins(x=.13)
        if o['source_gap']:
            lo,hi=o['source_gap']
            a.axvspan(lo,hi,color='white',zorder=6)
            for v in [lo,hi]:
                a.plot([v-.12,v+.12],[1.02,.98],lw=g.unit,transform=a.get_xaxis_transform(),
                       clip_on=False,color='black',zorder=7)
            a.plot([lo,hi],[1,1],color='white',lw=2*g.unit,transform=a.get_xaxis_transform(),zorder=6)
    else:
        a.set_xticks(ticks,words,rotation=o['rotation'],ha='right' if o['rotation']>0 else 'center')
        a.set_xlim(-.66,n-.34)
        if o['condition_rows']:
            a.set_xticks([])
            for j,(label,values) in enumerate(o['condition_rows'].items()):
                if len(values)!=len(ticks):raise ValueError('Supply one condition value per bar')
                yy=-.105-.121*j
                a.text(0,yy,label,transform=a.transAxes,fontsize=g.font,ha='right',va='center')
                for i,v in zip(ticks,values):
                    a.text(i,yy,str(v),transform=a.get_xaxis_transform(),fontsize=.85*g.font,ha='center',va='center')
        a.margins(y=.13)
    g.limits(a)
    comparisons(g,a,positions)
