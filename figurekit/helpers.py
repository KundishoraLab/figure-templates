"""Reusable graphs. All controls, aliases and preview data live beside their helper."""
import math
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from .paired import paired_bars
from .clouds import embedding,quadrants
from .variants import scatter_groups,draw_density,compact_boxes,four_counts,line_regions
from .model import Field, register
from ._paper import neglog, distinct, number, jitter

TEAL='#197b7c'
BERRY='#a33460'
BLUE='#527bad'
GOLD='#ca9230'
COLORS=[TEAL,BERRY,BLUE,GOLD,'#87609e']

def text(default=''):return Field('text',default)
def switch(default=True):return Field('bool',default)
def color(default):return Field('color',default)
def num(default,lo=0,hi=100):return Field('number',default,low=lo,high=hi)
def choice(*items):return Field('choice',items[0],choices=items)
def js(default=None,hint=''):return Field('json',default,hint)
def bounds():return js(None,'Auto (null) or [minimum, maximum]')
def axes(x,y):
    return dict(xlabel=text(x),ylabel=text(y),xlim=bounds(),ylim=bounds())

MARKERS=dict(marker_size=num(8,1,40),opacity=num(.6,0,1))
PALETTE=js(COLORS,'List of hex colors, in group order')
def groups(rows):
    result={}
    for row in rows:result.setdefault(row.get('group',''),[]).append(row)
    return result

def dots(g,a,x,y,c,marker='o'):
    a.scatter(x,y,s=(g.unit*g.opts['marker_size'])**2,marker=marker,
              facecolor=to_rgba(c,g.opts['opacity']),edgecolor='#242134',linewidth=.66*g.unit,zorder=3)

def tags(g,a,rows,x,y):
    for row,xx,yy in zip(rows,x,y):
        if not row.get('label'):continue
        coords=(row.get('label_x'),row.get('label_y'))
        if bool(coords[0])!=bool(coords[1]):
            raise ValueError('Supply both label_x and label_y, or leave both blank')
        target=(number(row,'label_x'),number(row,'label_y')) if all(coords) else (0,g.font*1.35)
        box=dict(fc='white',ec='#37465b',pad=2*g.unit,lw=g.unit) if g.opts.get('boxed') else None
        ring=g.opts.get('ring_labels')
        if ring:
            a.scatter([xx],[yy],s=(g.unit*g.opts['marker_size'])**2,facecolor='none',
                      edgecolor='black',linewidth=1.9*g.unit,zorder=5)
        if row.get('box'):
            box=dict(boxstyle='square,pad=.36',fc=row['box'],ec='#213459',lw=1.7*g.unit)
        a.annotate(row['label'],(xx,yy),xytext=target,
                   textcoords='data' if all(coords) else 'offset points',ha='center',va='center',
                   fontsize=g.font*(1 if ring else .85)*g.opts.get('label_scale',1),bbox=box,weight='bold' if row.get('box') else 'normal',
                   zorder=6,arrowprops=dict(arrowstyle='-',lw=(1.65 if ring else 1)*g.unit,shrinkB=0,shrinkA=0))

def demo():
    rng=np.random.default_rng(193)
    xy=rng.normal(0,1.1,240)
    volcano=[dict(log2fc=round(x,3),p=float('%.4g'%10**(-abs(x)*rng.uniform(.5,2.1)))) for x in xy]
    scatter=[dict(x=round(x,3),y=round(x+rng.normal(0,.9),3)) for x in xy[:120]]
    reps=[dict(group=name,value=round(v,2)) for i,name in enumerate(['Control','Test A','Test B'])
          for v in rng.normal([1.3,2.4,1.8][i],.22,9)]
    heat=[dict(feature=f'Gene {f+1}',sample=f'S{j+1}',group=group,value=round(rng.normal(t*(-1)**(f//3),.6),2))
          for f in range(6) for group,t in zip(['Control','Test A','Test B'],[-1.2,1.2,.1]) for j in range(5)]
    return volcano,scatter,reps,heat
VOL,SCAT,REP,HEAT=demo()

@register('volcano','Volcano','Association','log2fc,p',
          'Use p or neglog10p. Optional status (up/down/other), label, label_x, label_y. No correction is applied.',
          {**axes('Log₂ fold change','−log₁₀ P'),**MARKERS,'cutoff':num(.05,1e-300,1),
           'min_abs_fc':num(0),'down':color(TEAL),'up':color(BERRY),'other':color('#c9d0d5'),
           'count_layout':choice('classic','header'),'count_arrows':switch(),'condition':text(''),
           'header_y':num(.94,.5,1.5),'count_size':num(1,.4,1.6),
           'top_labels':num(0,0,15),'label_layout':choice('point','rails'),
           'tint_boxes':switch(False),'label_scale':num(1,.35,2),
           'show_four':switch(False),'classes':js(['Control','Test']),
           'edge_width':num(.66,0,4),'other_size':num(0,0,40),'ring_labels':switch(False),
           'counts':switch(),'thresholds':switch(False),'boxed':switch(False)},VOL,
          aliases=('differential expression','fold change','DEG'))
def volcano(g):
    a=g.plot()
    o=g.opts
    x=[number(r,'log2fc') for r in g.rows]
    y=[neglog(r) for r in g.rows]
    st=[]
    for r,xx,yy in zip(g.rows,x,y):
        sig=yy>=-math.log10(o['cutoff']) and abs(xx)>=o['min_abs_fc'] and xx!=0
        st.append(r.get('status') or (('up' if xx>0 else 'down') if sig else 'other'))
    if o['count_layout']=='header' and any((s=='up' and v<=0) or (s=='down' and v>=0) for v,s in zip(x,st)):
        raise ValueError('Explicit status disagrees with the direction of log2fc')
    if not set(st)<=set(['up','down','other']):raise ValueError('Unknown status')
    for k in ('other','down','up'):
        mask=np.array(st)==k
        if o['ring_labels'] or o['other_size'] or o['edge_width']!=.66:
            size=(o['other_size'] or o['marker_size']) if k!='up' else o['marker_size']
            width=o['edge_width'] if k=='up' else 0
            a.scatter(np.array(x)[mask],np.array(y)[mask],s=(g.unit*size)**2,
                      facecolors=to_rgba(o[k],o['opacity']),edgecolors='#26232a',
                      linewidths=g.unit*width,zorder=3,clip_on=False)
        else:
            dots(g,a,np.array(x)[mask],np.array(y)[mask],o[k])
    from .annotations import header,hits
    decorated=o['count_layout']=='header' or o['top_labels'] or o['label_layout']=='rails' or o['tint_boxes']
    if not decorated:tags(g,a,g.rows,x,y)
    if o['count_layout']=='header':
        header(g,a,x,st)
    elif o['counts'] and o['show_four']:
        four_counts(g,a,x,st)
    elif o['counts']:
        for k,side in [('up',.98),('down',.02)]:
            a.text(side,.98,f'{st.count(k)} {k}',transform=a.transAxes,fontsize=g.font,
                   va='top',ha='right' if side>.5 else 'left',color=o[k],weight='bold')
    if o['thresholds']:
        a.axhline(-math.log10(o['cutoff']),lw=g.unit,ls='--',color='#6d747d')
        for v in {-o['min_abs_fc'],o['min_abs_fc']}:
            a.axvline(v,color='#6d747d',lw=g.unit,ls='--')
    a.margins(x=.13)
    a.set_ylim(0,max(.01,max(y)*1.3))
    if o['label_layout']=='rails':
        half=max(max(map(abs,x)),o['min_abs_fc'],.01)*1.87
        a.set_xlim(-half,half)
    if o['count_layout']=='header':
        ymax=max(max(y),-math.log10(o['cutoff']) if o['thresholds'] else 0,.01)
        a.set_ylim(0,ymax*1.30)
    g.limits(a)
    if decorated:tags(g,a,hits(g,a,x,y,st),x,y)

@register('scatter','Scatter & fit','Association','x,y',
          'Optional labels with label_x and label_y. Fit and Pearson r use all rows. No P value is inferred.',
          {**axes('Predictor','Outcome'),**MARKERS,'color':color(BERRY),'fit':switch(),'pearson':switch(),
           'grouped':switch(False),'legend':switch(),'palette':PALETTE,'log_x':switch(False),
           'density':switch(False),'bandwidth':num(1,.05,6),
           'view':choice('xy','embedding','quadrants'),
           'encoding':choice('category','continuous'),'category_order':js(None),
           'gradient':js(['#ecebea','#f5b270','#dc7909']),'scale_title':text('Value'),
           'limits':bounds(),'equal_aspect':switch(),'raster_points':switch(False),
           'gates':js({},'Optional object mapping each facet to [x, y] cutoffs'),
           'facet_ylabels':js({}),'facet_notes':js({}),'source_cloud':js(None,'Reference only')},SCAT,
          aliases=('correlation','regression','grouped scatter','density contours','KDE','embedding','UMAP','feature plot','flow gates','quadrants'))
def scatter(g):
    if g.opts['view']=='embedding':return embedding(g)
    if g.opts['view']=='quadrants':return quadrants(g)
    a=g.plot()
    x,y=np.array([[number(r,'x'),number(r,'y')] for r in g.rows]).T
    if g.opts['log_x']:
        if np.min(x)<=0:raise ValueError('Log x requires positive values')
        a.set_xscale('log')
    if g.opts['grouped']:
        scatter_groups(g,a,groups(g.rows))
    else:
        dots(g,a,x,y,g.opts['color'])
        if g.opts['density'] and len(x)>4:draw_density(g,a,x,y,g.opts['color'])
    if g.opts['fit'] and np.ptp(x):
        xx=np.geomspace(x.min(),x.max(),120) if g.opts['log_x'] else np.array([x.min(),x.max()])
        a.plot(xx,np.polyval(np.polyfit(x,y,1),xx),color='#1a2331',lw=2.2*g.unit)
    if g.opts['pearson'] and len(x)>=3 and np.ptp(x) and np.ptp(y):
        a.text(.03,.98,f'r = {np.corrcoef(x,y)[0,1]:.2f}   n = {len(x)}',transform=a.transAxes,
               fontsize=g.font,va='top')
    tags(g,a,g.rows,x,y)
    a.margins(.16)
    g.limits(a)

@register('pathways','Ranked pathways','Enrichment','pathway,p','Supply p or neglog10p. Rows retain input order.',
          dict(color=color('#78aeb8'),xlabel=text('−log₁₀ P'),xlim=bounds(),fade=switch(),
               top_axis=switch(False),label_mode=choice('inside','outside'),edge=switch(False),
               bar_height=num(.8,.05,1)),
          [dict(pathway=k,p=10**-v) for k,v in zip(['Complement','Coagulation','Adhesion','Endocytosis','Transport'],[12,10,9,7,5])],
          aliases=('enrichment bars','horizontal bars','GO'))
def pathways(g):
    o=g.opts
    outside=o['label_mode']=='outside'
    a=g.plot(.28,.13,.63,.53) if outside or o['top_axis'] else g.plot(.08,.18,.86,.63)
    n=len(g.rows)
    for i,r in enumerate(g.rows):
        fill=r.get('color') or o['color']
        a.barh(i,neglog(r),height=o['bar_height'],color=to_rgba(fill,1-.7*i/n if o['fade'] else 1),
               edgecolor='black' if o['edge'] else 'none',lw=.95*g.unit)
        a.text(-.02 if outside else .025,i,r['pathway'],transform=a.get_yaxis_transform(),
               ha='right' if outside else 'left',va='center',fontsize=g.font*min(1.05,9/n))
    a.set_yticks([])
    if g.frame:a.set_ylim(n-.34,-.66)
    else:a.invert_yaxis()
    if o['top_axis']:
        a.xaxis.tick_top()
        a.xaxis.set_label_position('top')
        a.spines['top'].set_visible(True)
        a.spines['bottom'].set_visible(False)
    g.limits(a)

@register('heatmap','Grouped heatmap','Matrix','feature,group,sample,value',
          'One row per cell. Column order follows group and sample appearance. No scaling or clustering.',
          dict(low=color('#376691'),middle=color('#f9f8ee'),high=color('#ab425a'),
               limits=bounds(),grid=switch(),scale_title=text('Value'),matrix_only=switch(False),cell_layout=js(None,'Position cells by key with independent count limits'),design=js(None,'Optional cell layout frame')),HEAT,aliases=('matrix','expression'))
def heatmap(g):
    if g.opts['cell_layout']:
        from .framed import positioned_heatmap
        return positioned_heatmap(g)
    o=g.opts
    features=distinct(g.rows,'feature')
    cohorts=distinct(g.rows,'group')
    pairs=[(k,s) for k in cohorts for s in distinct([r for r in g.rows if r['group']==k],'sample')]
    values={(r['feature'],r['group'],r['sample']):number(r,'value') for r in g.rows}
    if len(values)!=len(g.rows):raise ValueError('Duplicate heatmap cell')
    if len(values)!=len(features)*len(pairs):raise ValueError('Incomplete heatmap matrix')
    z=np.array([[values[k,c,s] for c,s in pairs] for k in features])
    lo,hi=o['limits'] if o['limits'] is not None else (z.min(),z.max())
    if lo==hi and o['limits'] is None:lo,hi=lo-.5,hi+.5
    if not np.isfinite([lo,hi]).all() or lo>=hi:raise ValueError('Invalid color limits')
    cmap=LinearSegmentedColormap.from_list('score',[o[k] for k in ('low','middle','high')])
    if o['matrix_only']:
        a=g.axes(0,0,1,1)
        a.set_axis_off()
        a.imshow(z,aspect='auto',cmap=cmap,vmin=lo,vmax=hi,interpolation='nearest')
        return
    a=g.axes(.24,.10,.57,.60)
    m=a.pcolormesh(z,cmap=cmap,vmin=lo,vmax=hi,edgecolors='white' if o['grid'] else 'none',lw=.6*g.unit)
    a.invert_yaxis()
    a.set_xticks([])
    a.set_yticks(np.arange(len(features))+.5,features,fontsize=g.font*min(1,11/len(features)))
    a.tick_params(length=0)
    left=0
    for c in cohorts:
        right=left+sum(k==c for k,s in pairs)
        a.plot([left+.12,left+.12,right-.12,right-.12],[1.015,1.045,1.045,1.015],
               transform=a.get_xaxis_transform(),lw=1.5*g.unit,color='black',clip_on=False)
        a.text((left+right)/2,1.065,c,ha='center',fontsize=g.font*.9,transform=a.get_xaxis_transform())
        left=right
    a.set_xlim(0,len(pairs))
    cb=g.axes(.855,.1,.036,.60)
    g.fig.colorbar(m,cax=cb,ticks=np.linspace(lo,hi,5),format='%.2g')
    cb.spines['outline'].set_linewidth(g.unit)
    g.text(.87,.76,o['scale_title'],.87)

GROUP_FIELDS=dict(ylabel=text('Value'),ylim=bounds(),palette=PALETTE,points=switch(),
                  marker_size=num(9,1,40),rotation=num(0,-90,90))

def draw_groups(g,style):
    a=g.plot(.16,.22,.78,.59)
    o=g.opts
    group=groups(g.rows)
    if '' in group:raise ValueError('Supply a group for each row')
    if style=='box' and o.get('point_style')=='compact':
        compact_boxes(g,a,group)
        return
    pts=[]
    for i,items in enumerate(group.values()):
        v=np.array([number(r,'value') for r in items])
        fill=o['palette'][i%len(o['palette'])]
        pts.append((v,fill))
        if style=='bar':
            a.bar(i,v.mean(),width=.65,color=to_rgba(fill,.65),edgecolor=fill,lw=g.unit*1.8)
            if o['error']!='none' and len(v)>1:
                e=v.std(ddof=1)/(np.sqrt(len(v)) if o['error']=='sem' else 1)
                a.errorbar(i,v.mean(),e,fmt='none',capsize=8*g.unit,ecolor='#172437',
                           lw=g.unit*1.7,capthick=g.unit*1.7)
        elif style=='box':
            a.boxplot([v],positions=[i],widths=.57,patch_artist=True,showfliers=not o['points'],
                      manage_ticks=False,boxprops=dict(facecolor=to_rgba(fill,.43),linewidth=g.unit),
                      whiskerprops=dict(linewidth=g.unit),capprops=dict(linewidth=g.unit),
                      medianprops=dict(color='#1b1b30',linewidth=g.unit*2),
                      flierprops=dict(markersize=g.unit*5))
        elif len(v)>1 and np.ptp(v)>0:
            vp=a.violinplot([v],positions=[i],widths=.8,showmedians=True,showextrema=False)
            vp['bodies'][0].set_facecolor(fill)
            vp['cmedians'].set_color('black')
        else:
            a.plot([i-.25,i+.25],[v[0]]*2,color=fill,lw=1.6*g.unit)
        a.update_datalim(np.column_stack([np.full(len(v),i),v]))
    a.autoscale_view()
    a.margins(y=.14)
    a.set_xticks(range(len(group)),list(group),rotation=o['rotation'],
                 ha='right' if o['rotation']>0 else 'left' if o['rotation']<0 else 'center')
    a.set_xlim(-.65,len(group)-.35)
    g.limits(a)
    if o['points']:
        span=np.ptp(a.get_ylim())
        step=g.width*.78/(len(group)+.3)
        for i,(v,fill) in enumerate(pts):
            size=o['marker_size']
            # Spread dense groups in a bounded, deterministic sequence.
            offsets=(np.array(jitter(v,(size+1)*min(g.width/440,g.height/330),span,g.height*.59,.26*step))/step
                     if len(v)<90 else np.random.default_rng(0).uniform(-.26,.26,len(v)))
            a.scatter(i+offsets,v,s=(size*g.unit)**2,facecolor='white',edgecolor=fill,
                      lw=1.45*g.unit,zorder=4)

@register('bars','Mean & replicates','Distribution','group,value',
          'One row per replicate. SEM and SD use sample SD. No tests performed.',
           {**GROUP_FIELDS,'data_frame':js(None,'Explicit group positions, intervals and replicate links'),'error':choice('sem','sd','none'),'paired':switch(False),
           'xlim':bounds(),'orientation':choice('vertical','horizontal'),'bar_style':choice('standard','outlined'),
           'point_fills':js(None),'point_edges':js(None),'first_fill':color('#ffffff'),
           'bracket_slots':js(None,'Reusable zero-based bar endpoints and geometry. No test results.'),
           'slot_labels':js([],'Optional strings for each saved link in order. Empty strings skip links.'),
           'condition_rows':js({},'Single bars. Row labels mapped to lists of one symbol per bar.'),
           'pair_base':switch(False),'single_width':num(.63,.1,.94),
           'pair_ticks':choice('group','series'),'pair_width':num(.30,.02,.48),
           'pair_spacing':num(.36,.1,.8),'legend':switch(),
           'brackets':js([],'List of left, right, height and text objects. See UPTAKE.md.'),
           'bracket_size':num(.81,.25,2),'control_ink':color('#161616'),'second_fill':color('#ffffff'),
           'source_gap':js(None,'Reference only')},REP,aliases=('error bars','bar dot','MFI','paired','grouped bars'))
def bars(g):
    if g.opts['data_frame']:
        from .framed import framed_bars
        return framed_bars(g)
    from .paired import outlined
    if g.opts['orientation']=='horizontal' or (not g.opts['paired'] and
            (g.opts['bar_style']=='outlined' or g.opts['brackets'] or g.opts['slot_labels'] or g.opts['condition_rows'])):return outlined(g)
    if g.opts['paired']:return paired_bars(g)
    draw_groups(g,'bar')

@register('distribution','Box or violin','Distribution','group,value',
          'Boxes show median, quartiles and 1.5 IQR whiskers. Violins show density and median.',
          {**GROUP_FIELDS,'style':choice('box','violin'),'point_style':choice('standard','compact'),
           'mean_marker':switch(False),'box_width':num(.8,.1,1),'jitter_width':num(.1,0,.48),
           'violin_frame':js(None,'Fixed-position outline violins with quartile boxes'),
           'source_boxes':js(None,'Reference-only digitized box summaries for compact style')},REP,aliases=('boxplot','violin','swarm'))
def distribution(g):
    if g.opts['violin_frame']:
        from .framed import framed_violin
        return framed_violin(g)
    draw_groups(g,g.opts['style'])

@register('ridges','Stacked curves','Distribution','group,x,height',
          'Pre-binned curves. Peak normalization scales each group independently. No FCS transform inferred.',
          dict(xlabel=text('Intensity'),xlim=bounds(),palette=PALETTE,normalize=switch(),log_x=switch(False),
               overlap=num(.5,0,2),opacity=num(.55,0,1)),
          [dict(group=gr,x=float(x),height=float(np.exp(-((x-i*1.2-3)/1.05)**2)))
           for i,gr in enumerate(('Control','Test A','Test B')) for x in np.linspace(0,9,80)],
          aliases=('flow cytometry','ridge','histogram','density'))
def ridges(g):
    o=g.opts
    a=g.plot(.13,.18,.80,.63) if g.frame else g.axes(.13,.18,.80,.63)
    d=groups(g.rows)
    common=max(number(r,'height') for r in g.rows)
    if '' in d:raise ValueError('Supply group names')
    for i,(name,rows) in enumerate(d.items()):
        x,h=np.array(sorted((number(r,'x'),number(r,'height')) for r in rows)).T
        if len(x)<2 or h.min()<0 or np.any(np.diff(x)<=0):
            raise ValueError('Each curve needs distinct x bins and nonnegative heights')
        if o['log_x'] and x.min()<=0:raise ValueError('Log x requires positive x')
        base=len(d)-i-1
        denom=h.max() if o['normalize'] else common
        y=base+h/(denom or 1)*(1+o['overlap'])
        col=o['palette'][i%len(o['palette'])]
        a.fill_between(x,base,y,color=col,lw=0,alpha=o['opacity'],zorder=2*i+1)
        a.plot(x,y,color=col,lw=1.3*g.unit,zorder=2*i+2)
        a.text(.02,base+(.5 if not g.frame else ((.38 if '\n' in name else .72) if i else 1+o['overlap']-.2)),name,transform=a.get_yaxis_transform(),fontsize=.87*g.font,zorder=2*len(d)+1)
    if o['log_x']:a.set_xscale('log')
    a.set_ylim(0,len(d)+o['overlap']+.12)
    a.set_yticks([])
    a.margins(x=0)
    g.limits(a)

@register('forest','Forest plot','Estimates','label,estimate,low,high',
          'Supply estimates and interval endpoints. Use reference 1 and log x for ratios.',
          dict(xlabel=text('Estimate'),xlim=bounds(),reference=js(0,'Number or null'),log_x=switch(False),color=color(TEAL)),
          [dict(label=k,estimate=v,low=v-.45,high=v+.45) for k,v in zip(['Study A','Study B','Study C','Study D'],[.6,.15,.35,-.2])],
          aliases=('confidence intervals','hazard ratios','odds ratios'))
def forest(g):
    a=g.axes(.28,.18,.65,.63)
    o=g.opts
    lo,v,hi=np.array([[number(r,k) for k in ('low','estimate','high')] for r in g.rows]).T
    if np.any(lo>v) or np.any(hi<v):raise ValueError('Require low ≤ estimate ≤ high')
    ref=o['reference']
    if ref is not None and (type(ref) not in (int,float) or not math.isfinite(ref)):
        raise ValueError('Reference must be a finite number or null')
    if o['log_x']:
        if lo.min()<=0 or (ref is not None and ref<=0):raise ValueError('Log x needs positive intervals and reference')
        a.set_xscale('log')
    if ref is not None:a.axvline(ref,color='#75818b',ls='--',lw=g.unit)
    a.errorbar(v,np.arange(len(v)),xerr=[v-lo,hi-v],fmt='s',color=o['color'],
               capsize=g.unit*5,capthick=g.unit*1.6,lw=g.unit*2,ms=g.unit*10)
    a.set_yticks(np.arange(len(v)),[r['label'] for r in g.rows])
    a.spines['left'].set_visible(False)
    a.tick_params(axis='y',length=0)
    a.set_ylim(len(v)-.5,-.5)
    g.limits(a)

@register('line','Line & band','Trends','x,y',
          'Optional group, low and high. Input endpoints define the shading. Rows sorted by x.',
          {**axes('Time','Response'),'palette':PALETTE,'markers':switch(),'legend':switch(),
           'log_x':switch(False),'log_y':switch(False),'split_at':js(None,'Optional x cutoff'),
           'trace_only':switch(False),'transpose':switch(False),'stroke':num(1.5,.1,20),'left_color':color('#f7f9fb'),'right_color':color('#fff8f0'),'grid':switch(False),'opacity':num(1,0,1)},
          [dict(group=k,x=x,y=v*x+.5,low=v*x+.24,high=v*x+.76) for k,v in [('A',.32),('B',.12)] for x in range(8)],
          aliases=('trajectory','time series','trend','threshold regions'))
def line(g):
    if g.opts['trace_only']:
        a=g.axes(0,0,1,1)
        a.set_axis_off()
        a.patch.set_visible(False)
        a.set_zorder(3)
        px=g.frame.u if g.frame else g.fig.get_figwidth()*72/g.doc['width']
        for i,(name,rs) in enumerate(groups(g.rows).items()):
            ordered=sorted(rs,key=lambda r:number(r,'x'))
            x=np.array([number(r,'x') for r in ordered])
            y=np.array([number(r,'y') for r in ordered])
            if len(x)<2 or np.any(np.diff(x)<=0):raise ValueError('A trace needs two or more distinct ordered coordinates')
            col=g.opts['palette'][i%len(g.opts['palette'])]
            if any(r.get('low') not in ('',None) or r.get('high') not in ('',None) for r in ordered):
                lower=np.array([number(r,'low') for r in ordered]);upper=np.array([number(r,'high') for r in ordered])
                if np.any(lower>upper):raise ValueError('Band lower bounds must not exceed upper bounds')
                if g.opts['transpose']:a.fill_betweenx(x,lower,upper,color=col,lw=0,alpha=.2)
                else:a.fill_between(x,lower,upper,color=col,lw=0,alpha=.2)
            if g.opts['transpose']:x,y=y,x
            a.plot(x,y,color=g.opts['palette'][i%len(g.opts['palette'])],lw=g.opts['stroke']*px)
        g.limits(a)
        return
    a=g.plot()
    d=groups(g.rows)
    for axis in ('x','y'):
        if g.opts['log_'+axis]:
            if any(number(r,axis)<=0 for r in g.rows):raise ValueError('Log axes require positive values')
            getattr(a,'set_'+axis+'scale')('log')
    for i,(key,rows) in enumerate(d.items()):
        rows=sorted(rows,key=lambda r:number(r,'x'))
        x,y=np.array([(number(r,'x'),number(r,'y')) for r in rows]).T
        if len(x)<2 or np.any(np.diff(x)<=0):raise ValueError('A line needs distinct x values per group')
        c=g.opts['palette'][i%len(g.opts['palette'])]
        if any(r.get('low') or r.get('high') for r in rows):
            lo,hi=np.array([(number(r,'low'),number(r,'high')) for r in rows]).T
            if np.any(lo>hi):raise ValueError('Reversed interval endpoints')
            if g.opts['log_y'] and lo.min()<=0:raise ValueError('Log y requires positive bounds')
            a.fill_between(x,lo,hi,lw=0,color=c,alpha=.17)
        a.plot(x,y,lw=g.unit*2.4,alpha=g.opts['opacity'],color=c,label=key or 'Series',marker='o' if g.opts['markers'] else None,ms=g.unit*6)
    if g.opts['legend'] and len(d)>1:
        legend=a.legend(frameon=False,fontsize=g.font*.88,loc='upper left' if g.frame else 'best',
                        handlelength=1.3,borderpad=0.1)
        for item in legend.get_lines():item.set_alpha(1)
    if g.opts['grid']:a.grid(alpha=.2,lw=g.unit)
    g.limits(a)
    line_regions(g,a)

@register('image','Single image','Illustration',description='A display-ready image, centered without stretching.',slots=('image',),
          aliases=('cartoon','photograph','schematic'))
def image(g):
    g.image('image',(.02,.02,.96,.80) if g.panel.get('title') or g.panel.get('letter') else (0,0,1,1))

@register('image_grid','Image grid','Illustration',description='Assign I_1_1, I_1_2, etc. Row and column numbers start at 1.',
          params=dict(rows=js(['Control','Test']),columns=js(['Channel 1','Merge'])),aliases=('microscopy','montage','immunofluorescence','molecular structure insets'))
def image_grid(g):
    rows,cols=g.opts['rows'],g.opts['columns']
    if not rows or not cols or len(rows)*len(cols)>100:raise ValueError('Grid requires 1–100 tiles')
    if g.frame and 'tile_box' in g.frame.spec:
        f=g.frame
        l,t,width,height=f.spec['tile_box']
        w,h=width/len(cols),height/len(rows)
        gap=f.spec.get('tile_gap',[6,4])
        for j,title in enumerate(cols):
            x=l+w*(j+.5)-gap[0]/2
            parts=title.rsplit('/',1)
            if len(parts)==2:
                f.text(x+5,t-9,parts[0]+'/',17,ha='right',color='#ab1419')
                f.text(x+5,t-9,parts[1],17,ha='left',color='#124794')
            else:f.text(x,t-9,title,17)
        for i,name in enumerate(rows):
            f.text(l-12,t+h*(i+.5)-gap[1]/2,name,17.3,rotation=90)
            for j in range(len(cols)):
                g.image(f'I_{i+1}_{j+1}',f.rect(l+j*w,t+i*h,w-gap[0],h-gap[1]))
        return
    w,h=.86/len(cols),.71/len(rows)
    for j,title in enumerate(cols):
        g.text(.11+w*(j+.5),.79,title,.9)
    for i,name in enumerate(rows):
        g.text(.055,.74-h*(i+.5),name,.86,rotation=90)
        for j in range(len(cols)):
            g.image(f'I_{i+1}_{j+1}',(.11+j*w,.74-(i+1)*h,w*.98,h*.98))

@register('workflow','Study workflow','Illustration',description='Original A-style branching schematic. Supply images for three slots.',
          params=dict(groups=js(['Control','Test']),age=text(),sex=text(),route=text(),reagent=text('Sample')),
          slots=('mouse','tube','syringe'),aliases=('mouse','experimental design','compartment workflow'))
def workflow(g):
    from copy import copy
    obj=copy(g)
    obj.panel={**g.panel,'params':g.opts}
    obj.original('A')

@register('receptors','Receptor schematic','Illustration',description='Original L-style pair of illustrations with zoomed insets.',
          params=dict(cells=js(['Cell A','Cell B']),receptors=js(['Target A','Target B'])),
          slots=('bbb','astrocyte','receptor1','receptor2'),aliases=('zoom','insets','BBB'))
def receptors(g):
    from copy import copy
    obj=copy(g)
    obj.panel={**g.panel,'params':g.opts}
    obj.original('L')

@register('text','Text block','Annotation',description='Editable text with manual line breaks.',
          params=dict(body=text('Your text'),color=color('#17283a'),size=num(1.2,.1,9)),
          aliases=('caption','annotation'))
def text_block(g):
    g.text(.5,.48,g.opts['body'],g.opts['size'],color=g.opts['color'])
