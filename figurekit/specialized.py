"""Three catalog families for overlaps, enrichment scores and layered networks."""
import math
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from .helpers import number,neglog,color,num,js,text,switch,axes,bounds,PALETTE,choice
from .design import Frame
from .model import register

class Inset(Frame):
    """Fit a fixed-aspect diagram inside the available content region."""
    def __init__(self,g,size):
        super().__init__(g,size)
        factor=min(g.width/self.w,g.height/self.h)
        self.fx=self.w*factor/g.width
        self.fy=self.h*factor/g.height
        self.top=0
        if not g.frame:
            self.fx*=.88
            self.fy*=.88
            self.top=.10
            self.u*=.88

    def rect(self,x,y,w,h):
        return ((1-self.fx)/2+self.fx*x/self.w,
                (1-self.top+self.fy)/2-(y+h)*self.fy/self.h,
                w*self.fx/self.w,h*self.fy/self.h)

@register('nested_sets','Nested sets','Overlap','label,value',
          'Three inclusive counts in outer-to-inner order. Exclusive counts are computed by subtraction. Areas are schematic.',
          dict(palette=js(['#fbefc9','#f6b784','#b7c67f']),
               ink_colors=js(['#cd841d','#a12514','#4b7828']),
               inclusive=js(['Total','Subset','Innermost']),
               exclusive=js(['Outer only','Middle only']),unit=text('items')),
          [dict(label=k,value=v) for k,v in zip(['Set A','Set B','Set C'],[190,83,45])],
          aliases=('nested circles','euler','venn','inclusive','overlap'))
def nested(g):
    o=g.opts
    vals=[number(r,'value') for r in g.rows]
    if len(vals)!=3 or not vals[0]>=vals[1]>=vals[2]>=0 or any(v!=int(v) for v in vals):
        raise ValueError('Expected exactly three nested integer counts, outer ≥ middle ≥ inner ≥ 0')
    n,m,k=map(int,vals)
    subset=[n-m,m-k,k]
    if len(o['inclusive'])!=3 or len(o['exclusive'])!=2:raise ValueError('Supply 3 inclusive and 2 exclusive labels')
    fr=Inset(g,[362,570])
    ink=o['ink_colors']
    # Each disk is tangent to the right edge. Areas do not encode magnitude.
    for j,box in enumerate([[55,122,231,231],[158,179,128,128],[215,214,70,70]]):
        fr.shape('ellipse',box,o['palette'][j],z=.5+j*.1)
        xx=[104,188,251][j]
        fr.text(xx,237,g.rows[j]['label'],19.6,color=ink[j])
        fr.text(xx,263,str(subset[j]),19.5,color=ink[j])
    for j,(l,r,y,dy) in enumerate([(53,291,120,5),(160,289,178,5),(216,285,285,-5)]):
        fr.line([(l,y+dy),(l,y),(r,y),(r,y+dy)],2.3)
        fr.line([((l+r)/2,y),((l+r)/2,y-dy)],2.2)
        title=o['inclusive'][j]
        gap=':\n' if j==2 else ': '
        fr.text([172,215,251][j],[100,161,326][j],title+gap+str([n,m,k][j])+' '+o['unit'],
                19.5,color=ink[j])
    for j,(x,y) in enumerate([(103,359),(188,417)]):
        fr.line([(x,277),(x,y)],2.2)
        fr.shape('ellipse',[x-6,y-6,12,12],'black')
        fr.text(x-10 if j==0 else x,y+29,o['exclusive'][j]+':\n'+str(subset[j])+' '+o['unit'],
                19.5,color=ink[j])

@register('enrichment','Enrichment dots','Enrichment','label,x,p,score',
          'X is supplied. P or neglog10p sets y. Color maps score. Optional label_x, label_y, ha, ink and size.',
          {**axes('Representation (%)','−log₁₀ FDR'),'scale_title':text('Score'),
           'limits':bounds(),'low':color('#f3f3f0'),'high':color('#073c73'),
           'marker_size':num(17,1,40),'labels':switch()},
          [dict(label=l,x=x,p=p,score=s) for l,x,p,s in
           [('Term A',2,.02,3),('Term B',5,.0007,6),('Term C',4,.00001,9)]],
          aliases=('bubble plot','enrichment score','protein classes'))
def enrichment(g):
    a=g.plot(.17,.2,.57,.6)
    o=g.opts
    rows=g.rows
    x=[number(r,'x') for r in rows]
    y=[neglog(r) for r in rows]
    score=[number(r,'score') for r in rows]
    lo,hi=o['limits'] if o['limits'] is not None else (min(score),max(score))
    if hi==lo and o['limits'] is None:lo,hi=lo-.5,hi+.5
    if not (math.isfinite(lo) and math.isfinite(hi) and hi>lo):raise ValueError('Invalid score limits')
    palette=LinearSegmentedColormap.from_list('score',[o['low'],o['high']])
    sizes=[number(r,'size') if r.get('size') else o['marker_size'] for r in rows]
    if min(sizes)<=0:raise ValueError('Marker diameter must be positive')
    m=a.scatter(x,y,c=score,s=(np.array(sizes)*g.unit)**2,cmap=palette,vmin=lo,vmax=hi,
                edgecolor='#343434',linewidth=.68*g.unit)
    a.margins(.32)
    g.limits(a)
    if o['labels']:
        for i,r in enumerate(rows):
            manual=bool(r.get('label_x'))
            if manual!=bool(r.get('label_y')):raise ValueError('Supply both label coordinates')
            dest=(number(r,'label_x'),number(r,'label_y')) if manual else (0,1.6*g.font)
            a.annotate(r['label'],(x[i],y[i]),xytext=dest,textcoords='data' if manual else 'offset points',
                       fontsize=g.font,ha=r.get('ha') or 'center',va='center',color=r.get('ink') or '#1c303c',
                       arrowprops=dict(arrowstyle='-',relpos=(.1,.95) if r.get('ha')=='left' else (.5,.5),lw=g.unit*1.35,shrinkA=2*g.unit,shrinkB=0))
    d=g.frame.spec if g.frame else {}
    coords=g.frame.rect(*d['colorbar']) if 'colorbar' in d else (.825,.23,.05,.39)
    cax=g.axes(*coords)
    cb=g.fig.colorbar(m,cax=cax,ticks=d.get('color_ticks',np.linspace(lo,hi,4)),format='%.2g')
    cax.set_ylabel('');cax.set_xlabel('')
    cb.outline.set_linewidth(.85*g.unit)
    cax.tick_params(direction='in',left=True,labelsize=.83*g.font)
    cax.set_title(o['scale_title'],fontsize=.84*g.font,pad=6*g.unit)

NETWORK=[dict(source=a,middle=b,target=c,component='',value='') for a,b,c in
         [('Ligand A','R1','Cell A'),('Ligand A','R2','Cell B'),('Ligand B','R3','Cell C')]]
NETWORK.extend(dict(source='',middle='',target=k,component=j,value=v)
               for k,p in zip(['Cell A','Cell B','Cell C'],[.4,.65,.25])
               for j,v in zip(['Type A','Type B'],[p,1-p]))

def network_data(rows):
    """Collapse duplicate legs, but reject contradictory styles or duplicate fractions."""
    left,middle,right,edges,comps=[],[],[],{},{}
    for r in rows:
        s,m,t=(r.get(k,'') for k in ('source','middle','target'))
        name=r.get('component')
        if not t:raise ValueError('Missing target')
        if name:
            if s or m:raise ValueError('Keep edge and composition rows separate')
            v=number(r,'value')
            parts=comps.setdefault(t,{})
            if name in parts or v<0:raise ValueError('Duplicate component or negative value')
            parts[name]=v
        else:
            if not (s and m):raise ValueError('Edges require source, middle and target')
            for col,key in [(left,s),(middle,m),(right,t)]:
                if key not in col:col.append(key)
            style=r.get('style') or '-'
            if style not in ('-','--',':','-.'):raise ValueError('Unknown edge style')
            for key in [(0,s,m),(1,m,t)]:
                if key in edges and edges[key]!=style:raise ValueError('Conflicting styles on a shared edge')
                edges[key]=style
    if not left or set(comps)!=set(right):
        raise ValueError('Every target must have an edge and a composition')
    for t,parts in comps.items():
        if not math.isclose(sum(parts.values()),1,abs_tol=1e-5):
            raise ValueError(f'Composition for {t} must sum to 1')
    return left,middle,right,edges,comps

@register('network_stack','Network & composition','Relationships','source,middle,target,component,value',
          'Mix edge rows (first three columns) with composition rows (last three). Per-target fractions must sum to 1. Optional style per edge.',
          dict(headings=js(['Source','Intermediate','Target']),stack_label=text('Proportion'),
               legend_title=text('Group'),palette=PALETTE,legend_colors=js(None),components=js(None),
               source_color=color('#050505'),middle_color=color('#ffda02'),link_color=color('#a5a5a5'),
               node_size=num(30,4,65),sort_parts=switch(False)),NETWORK,
          aliases=('layered graph','receptor network','stacked proportions','tripartite'))
def network_stack(g):
    o=g.opts
    left,mid,right,edges,comps=network_data(g.rows)
    names=list(dict.fromkeys(k for parts in comps.values() for k in parts))
    order=o['components'] or names
    if len(order)!=len(names) or set(order)!=set(names):raise ValueError('components must list each category once')
    if len(order)>6 or len(o['palette'])<len(order):raise ValueError('Provide one color per component, up to six')
    colors=dict(zip(order,o['palette']))
    if len(o['headings'])!=3:raise ValueError('Supply three column headings')
    f=Inset(g,[790,734])
    centers=[103,322,541]
    coords={}
    for col,labels in enumerate([left,mid,right]):
        f.text([90,322,556][col],55,o['headings'][col],19.4)
        ys=np.linspace(99,632,len(labels)) if len(labels)>1 else [365]
        for label,y in zip(labels,ys):coords[col,label]=(centers[col],y)
    size=min(o['node_size'],480/max(map(len,[left,mid,right])))
    for (col,start,end),ls in edges.items():
        x,y=coords[col,start]
        xx,yy=coords[col+1,end]
        f.line([(x+size*.70,y),(xx-size*.75,yy)],1.65,o['link_color'],ls,col==1,12,z=.9)
    for (col,l),(x,y) in coords.items():
        fill=[o['source_color'],o['middle_color']][col] if col<2 else colors[max(comps[l],key=comps[l].get)]
        f.shape('ellipse',[x-size/2,y-size/2,size,size],fill)
        f.text(x+[-.65,0,.54][col]*size,y,l,19.6,ha=['right','center','left'][col])
    # The X dimension of each colored rectangle is in actual fraction units.
    ax=g.axes(*f.rect(645,58,131,616))
    for t in right:
        y=coords[2,t][1]
        parts=list(comps[t].items())
        if o['sort_parts']:parts.sort(key=lambda pair:-pair[1])
        base=0
        for name,v in parts:
            ax.barh(y,v,height=min(27,430/len(right)),left=base,color=colors[name],lw=0)
            base+=v
    ax.set_xlim(0,1);ax.set_ylim(674,58)
    ax.set_xticks([0,.5,1],['0','0.5','1'])
    ax.set_yticks([coords[2,t][1] for t in right],['']*len(right))
    for spine in ax.spines.values():spine.set_visible(True);spine.set_linewidth(f.u)
    ax.tick_params(labelsize=f.u*16*g.opts['font_scale'],length=4*f.u,pad=4*f.u,width=f.u)
    f.text(708,721,o['stack_label'],18)
    f.text(74,697,o['legend_title'],18.5)
    swatches=o['legend_colors'] or o['palette']
    rows=(len(order)+1)//2
    # Source example groups two adjacent entries vertically in each legend column.
    for i,k in enumerate(order):
        x=162+196*(i//rows)
        y=696+(i%rows-(rows-1)/2)*min(39,72/rows)
        f.shape('rect',[x,y-9,46,19],swatches[i])
        f.text(x+54,y,k,19,ha='left')
