"""Scatter display modes. Inputs are precomputed coordinates, never inferred cells."""
from copy import deepcopy
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from ._paper import number, distinct
from .model import records, decode_image, validate

def _categories(g):
    order=g.opts['category_order']
    actual=distinct(g.rows,'group') if g.rows else []
    names=order if order is not None else actual
    if not names or '' in names or len(set(names))!=len(names) or set(actual)-set(names):
        raise ValueError('Supply distinct group names and include all observed groups')
    palette=g.opts['palette']
    if len(palette)<len(names):raise ValueError('Provide one palette color per group')
    return dict(zip(names,palette))

def _key(g,colors):
    d=g.frame.spec if g.frame else {}
    if 'key_at' in d:
        x,y=d['key_at']
        radius=d.get('key_dot',10)/2
        step=min(d.get('key_step',20),(g.frame.h-y-4)/len(colors))
        for i,(k,c) in enumerate(colors.items()):
            yy=y+i*step
            g.frame.shape('ellipse',[x-radius,yy-radius,2*radius,2*radius],color=c)
            g.frame.text(x+radius+10,yy,k,min(d.get('font_size',17),step*.91),ha='left')
    else:
        step=min(.085,.7/len(colors))
        for i,(k,c) in enumerate(colors.items()):
            y=.73-step*i
            g.text(.68,y,'●',.86,color=c)
            g.text(.71,y,k,min(.95,11/len(colors)),ha='left')

def _source(g,slot):
    if g.panel['source']!='reference' or g.rows:
        raise ValueError('A source cloud cannot be combined with observations')
    return decode_image(g.doc['assets'][g.panel['assets'][slot]])

def embedding(g):
    """Off-axis category or feature map. Input x and y are shared plotting units."""
    o=g.opts
    d=g.frame.spec if g.frame else {}
    rect=g.frame.rect(*d['plot']) if 'plot' in d else (.035,.07,.59,.75)
    ax=g.axes(*rect)
    ax.set_axis_off()
    continuous=o['encoding']=='continuous'
    src=o['source_cloud']
    colors=None if continuous else _categories(g)
    points={}
    if continuous:
        values=[number(r,'value') for r in g.rows]
        limits=o['limits']
        if limits is None:
            if not values:raise ValueError('A reference feature requires color limits')
            lo,hi=min(values),max(values)
            if lo==hi:lo,hi=lo-.5,hi+.5
        else:lo,hi=limits
        if not np.isfinite([lo,hi]).all() or lo>=hi:raise ValueError('Invalid feature limits')
        cm=LinearSegmentedColormap.from_list('feature',o['gradient'])
        norm=Normalize(lo,hi,clip=True)
        points=dict(c=values,cmap=cm,norm=norm)
    if src:
        ax.imshow(_source(g,src['slot']),interpolation=src.get('interpolation','none'))
    else:
        x,y=np.array([[number(r,'x'),number(r,'y')] for r in g.rows]).T
        if not continuous:points['c']=[colors[r['group']] for r in g.rows]
        ax.scatter(x,y,**points,s=(g.unit*o['marker_size'])**2,lw=0,alpha=o['opacity'],
                   rasterized=o['raster_points'])
        if o['equal_aspect']:ax.set_aspect('equal',adjustable='box')
        ax.margins(.025)
        g.limits(ax)
    if not o['legend']:return
    if continuous:
        cbox=g.frame.rect(*d['colorbar']) if 'colorbar' in d else (.77,.19,.052,.43)
        cax=g.axes(*cbox)
        cax.set_xlabel('');cax.set_ylabel('')
        cb=g.fig.colorbar(ScalarMappable(norm,cmap=cm),cax=cax,ticks=d.get('color_ticks'))
        cb.outline.set_visible(False)
        cax.tick_params(labelsize=.78*g.font,left=False,length=4*g.unit,width=g.unit,color='white',direction='in')
        cax.set_title(o['scale_title'],fontsize=g.font,pad=(3 if src else 11)*g.unit)
    else:_key(g,colors)

def quadrants(g):
    """One or more overlaid scatterplots in display space with optional cutoffs."""
    o=g.opts
    d=g.frame.spec if g.frame else {}
    src=o['source_cloud']
    names=list(src['facets']) if src else distinct(g.rows,'facet')
    colors=_categories(g)
    if not names or '' in names or len(names)>6:raise ValueError('Supply one to six facet names')
    if (set(o['gates'])|set(o['facet_notes'])|set(o['facet_ylabels']))-set(names):
        raise ValueError('Unknown facet name in gates, facet_notes or facet_ylabels')
    n=len(names)
    for i,k in enumerate(names):
        boxes=d.get('facet_boxes',[])
        rect=g.frame.rect(*boxes[i]) if len(boxes)==n else ((i+.22)/n,.22,.69/n,.51)
        a=g.axes(*rect)
        a.spines[['top','right']].set_visible(True)
        for s in a.spines.values():
            s.set_linewidth(.9*g.unit);s.set_color('#494949')
        a.set_xlabel(o['xlabel'],fontsize=g.font,labelpad=5*g.unit)
        a.set_ylabel(o['facet_ylabels'].get(k,o['ylabel']),fontsize=g.font,labelpad=6*g.unit)
        if src:
            meta=src['facets'][k]
            a.imshow(_source(g,meta['slot']),extent=(0,1,0,1),aspect='auto',interpolation='none')
            for axis in 'xy':
                ticks=meta[axis+'ticks']
                getattr(a,'set_'+axis+'ticks')(ticks,meta[axis+'labels'])
                minor=[u+np.log10(j)*(v-u) for u,v in zip(ticks[:-1],ticks[1:]) for j in range(2,10)]
                getattr(a,'set_'+axis+'ticks')(minor,minor=True)
            a.set_xlim(0,1);a.set_ylim(0,1)
        else:
            sub=[r for r in g.rows if r['facet']==k]
            a.scatter([number(r,'x') for r in sub],[number(r,'y') for r in sub],
                      c=[colors[r['group']] for r in sub],s=(o['marker_size']*g.unit)**2,
                      lw=0,alpha=o['opacity'],rasterized=o['raster_points'])
            if k in o['gates']:
                x,y=o['gates'][k]
                if not np.isfinite([x,y]).all():raise ValueError('Gate coordinates must be finite')
                a.axvline(x,color='black',lw=1.25*g.unit)
                a.axhline(y,color='black',lw=1.25*g.unit)
            g.limits(a)
            a.text(.97,.79,k,ha='right',va='center',fontsize=.88*g.font,
                   weight='bold',transform=a.transAxes)
            a.text(.96,.96,o['facet_notes'].get(k,''),transform=a.transAxes,
                   ha='right',va='top',fontsize=.75*g.font,color=list(colors.values())[-1])
        a.tick_params(labelsize=.68*g.font,length=4*g.unit,width=.85*g.unit,pad=3*g.unit)
        a.tick_params(which='minor',length=2*g.unit,width=.68*g.unit)
        if o['legend']:
            for j,(group,c) in enumerate(colors.items()):
                a.text((j+.44)/len(colors),1.02,group,ha='center',va='bottom',
                       fontsize=min(.96,2.3/len(colors))*g.font,color=c,transform=a.transAxes)

def map_embedding(doc,data,fields,*,x='x',y='y',source='user'):
    """Copy one coordinate table to named maps. fields maps letters to column names.

    Category/continuous encoding comes from each panel. Selected panels are reset,
    with identical row order and bounds. Other panels retain their source tags.
    """
    from .composer import reset_panel
    from .model import VERSION
    if source not in ('user','synthetic') or not fields:raise ValueError('Supply field mappings and source')
    result=deepcopy(validate(doc))
    result['kit_version']=VERSION
    rows=records(data)
    if not rows:raise ValueError('No coordinates supplied')
    limits={}
    for key,axis in [(x,'x'),(y,'y')]:
        a=[number(r,key) for r in rows]
        lo,hi=min(a),max(a)
        pad=(hi-lo)*.03 if hi>lo else 1
        limits[axis+'lim']=[lo-pad,hi+pad]
    for key,column in fields.items():
        inds=[i for i,p in enumerate(result['panels']) if p['letter']==key]
        if len(inds)!=1:raise ValueError(f'Expected one panel named {key}')
        i=inds[0]
        p=reset_panel(result['panels'][i])
        if p['kind']!='scatter' or p['params'].get('view')!='embedding':
            raise ValueError(f'Panel {key} must be an embedding')
        continuous=p['params'].get('encoding')=='continuous'
        target='value' if continuous else 'group'
        if continuous:
            for r in rows:number(r,column)
            p['params']['scale_title']=column
        elif any(not r[column] for r in rows):raise ValueError('Empty embedding category')
        p['params'].update(deepcopy(limits))
        p.update(title=column,source=source,data=[{'x':r[x],'y':r[y],target:r[column]} for r in rows])
        result['panels'][i]=p
    used={name for p in result['panels'] for name in p['assets'].values()}
    result['assets']={k:v for k,v in result['assets'].items() if k in used}
    return validate(result)
