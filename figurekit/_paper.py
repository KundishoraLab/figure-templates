"""Original A–S style profiles. Coordinates use the source image frame."""
from pathlib import Path
import argparse
import csv
import json
import math
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, Circle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from matplotlib import font_manager
from PIL import Image

HERE = Path(__file__).resolve().parent
W, H = 1629, 2047
# Layout is in the source image's coordinate system (x right, y down).
# Each tuple gives left, top, right, bottom, letter x/y, heading x/y.
LAYOUT = {
 'A':(5,0,335,463,9,13,175,26), 'B':(335,0,896,463,348,13,620,26),
 'C':(896,0,1288,463,902,14,1100,26), 'D':(1288,0,1626,463,1291,13,1466,26),
 'E':(5,464,601,945,7,482,319,492), 'F':(601,464,1626,945,660,499,1099,508),
 'G':(5,958,347,1360,8,980,188,992), 'H':(5,1360,347,1714,7,1379,192,1391),
 'I':(350,958,813,1714,413,980,613,1002), 'J':(816,958,1216,1360,882,980,1045,1002),
 'K':(1216,958,1626,1360,1326,980,1494,1002), 'L':(816,1360,1300,1714,827,1379,1042,1391),
 'M':(1300,1360,1626,1714,1323,1379,1481,1391),
 'N':(5,1716,295,H,7,1739,152,1751), 'O':(295,1716,550,H,299,1739,427,1751),
 'P':(550,1716,817,H,559,1739,683,1751), 'Q':(817,1716,1093,H,829,1739,961,1751),
 'R':(1093,1716,1377,H,1104,1739,1234,1749), 'S':(1377,1716,1626,H,1385,1739,1514,1751)}

def setup():
    installed = {f.name for f in font_manager.fontManager.ttflist}
    family = next(n for n in ['Arial','Liberation Sans','DejaVu Sans'] if n in installed)
    mpl.rcParams.update({'font.family':family,'axes.unicode_minus':False,
                         'pdf.fonttype':42,'svg.fonttype':'none','mathtext.fontset':'stixsans',
                         'savefig.bbox':None,'axes.grid':False,'axes.facecolor':'white'})

def read_config(root):
    return json.loads((Path(root)/'config.json').read_text(encoding='utf-8'))

def number(row, key):
    x = float(row[key])
    if not math.isfinite(x):
        raise ValueError(f'{key} must be finite')
    return x

def distinct(rows, field):
    return list(dict.fromkeys(r[field] for r in rows))

def neglog(row):
    if row.get('neglog10p'):
        val = number(row,'neglog10p')
        if val < 0:
            raise ValueError('neglog10p must be nonnegative')
        return val
    p = number(row,'p')
    if not 0 < p <= 1:
        raise ValueError('p must lie in (0,1]. For underflow use neglog10p.')
    return -math.log10(p)

class Panel:
    """Coordinates are mapped to one user-supplied region of a Matplotlib figure."""
    def __init__(self, fig, key, root, cfg, bounds):
        self.fig, self.key, self.root, self.cfg = fig,key,Path(root),cfg
        l,t,r,b,*_ = LAYOUT[key]
        x,y,w,h = bounds
        fw,fh = fig.get_size_inches()
        scale = min(fw*w/(r-l),fh*h/(b-t))
        self.sx,self.sy = scale/fw,scale/fh
        self.ox = x+w/2 - (l+r)*self.sx/2
        self.oy = y+h/2 + (t+b)*self.sy/2
        self.u = 72*scale  # source pixels to typographic points
        self.font = self.u*cfg.get('font_scale',1)
        self.axes = []

    def xy(self,x,y):
        return self.ox+x*self.sx, self.oy-y*self.sy

    def txt(self,x,y,label,size=18.7,**kwargs):
        kwargs.setdefault('ha','center')
        kwargs.setdefault('va','center')
        return self.fig.text(*self.xy(x,y),label,fontsize=self.font*size,**kwargs)

    def line(self,points,width=1.3,**kwargs):
        x,y = zip(*(self.xy(*pt) for pt in points))
        self.fig.add_artist(Line2D(x,y,lw=self.u*width,color='black',
                                   transform=self.fig.transFigure,**kwargs))

    def shape(self,points,color):
        self.fig.add_artist(Polygon([self.xy(*p) for p in points],facecolor=color,
                                    transform=self.fig.transFigure))

    def ax(self,l,t,r,b,frame=True,tick=15,line=1.25):
        a = self.fig.add_axes([*self.xy(l,b),(r-l)*self.sx,(b-t)*self.sy])
        self.axes.append(a)
        a.set_gid(f'{self.key}_axes_{len(self.axes)}')
        a.spines[['right','top']].set_visible(False)
        for spine in a.spines.values():
            spine.set_linewidth(line*self.u)
        a.tick_params(width=line*self.u,length=7*self.u,pad=6*self.u,labelsize=tick*self.font)
        a.xaxis.set_major_locator(MaxNLocator(5))
        a.yaxis.set_major_locator(MaxNLocator(5))
        if not frame:
            a.set_axis_off()
        return a

    def picture(self,key,box,optional=False):
        """Place a PNG/JPEG/TIFF without altering its aspect ratio or contrast."""
        from .model import decode_image
        name = self.cfg.get('assets',{}).get(key,key+'.png')
        if optional and name not in self.cfg['_images']:
            return
        raster = decode_image(self.cfg['_images'][name])
        a = self.ax(*box,frame=False)
        a.imshow(raster,aspect='equal',interpolation='none')

    def rows(self):
        return self.cfg['records']

    def limits(self,a):
        for axis in 'xy':
            for arg in ['ticks','ticklabels','lim']:
                k = axis+arg
                if k in self.cfg:
                    getattr(a,'set_'+k)(self.cfg[k])

def workflow(g):
    c = g.cfg
    dy,dx = (0,0) if g.key=='A' else (946,2)
    names = c['groups']
    if not 1<=len(names)<=3:
        raise ValueError('Workflow requires one to three groups')
    ys = [238] if len(names)==1 else np.linspace(135,342,len(names))
    for name,y in zip(names,ys):
        g.picture('mouse',(172+dx,y-20+dy,294+dx,y+42+dy))
        g.txt(228+dx,y+48+dy,name)
    g.line([(166+dx,ys[0]+dy),(140+dx,ys[0]+dy),(140+dx,ys[-1]+dy),(166+dx,ys[-1]+dy)],1.65)
    g.line([(117+dx,238+dy),(140+dx,238+dy)])
    g.txt(245,100+dy,c.get('age',''))
    symbol = {'male':'♂','female':'♀'}.get(c.get('sex'),c.get('sex',''))
    g.txt(186,98+dy,symbol,29,fontfamily='DejaVu Sans')
    if g.key=='A':
        g.txt(73,109,c['reagent'])
        g.picture('tube',(45,134,98,245))
    else:
        g.txt(80,1099,c['reagent'])
        g.picture('protein',(27,1118,132,1193))
    g.picture('syringe',(39+dx,242+dy,113+dx,292+dy))
    g.txt(62 if not dy else 78,304+dy,c.get('route',''))

def volcano(g):
    c,u=g.cfg,g.u
    b = g.key=='B'
    a = g.ax(*( (412,59,815,394) if b else (123,523,526,858) ))
    rows = g.rows()
    x = np.array([number(r,'log2fc') for r in rows])
    y = np.array([neglog(r) for r in rows])
    cutoff,fc = c.get('cutoff',.05),c.get('min_abs_fc',0)
    if not 0 < cutoff <= 1 or fc < 0:
        raise ValueError('Invalid significance cutoff')
    direction = np.where(x>0,'up','down')
    auto = np.where((y>=-math.log10(cutoff)) & (abs(x)>=fc) & (x!=0),direction,'other')
    status = np.array([r.get('status') or s for r,s in zip(rows,auto)])
    if not set(status)<= {'up','down','other'}:
        raise ValueError('status must be up, down, other, or blank')
    colors = c.get('colors',['#188887','#900846'] if b else ['#558332','#874902'])
    for i,k in enumerate(['down','up']):
        bg=(status=='other')&(direction==k)
        sig=status==k
        a.scatter(x[bg],y[bg],s=(10.8*u)**2,facecolor='#dedede' if b else colors[i],
                  edgecolor='none' if b else '#333333',lw=.65*u,alpha=.38 if b else .13,clip_on=False)
        a.scatter(x[sig],y[sig],s=(11*u)**2,
                  facecolor=mpl.colors.to_rgba(colors[i],(.30 if i==0 else .48) if b else .66),
                  edgecolor='#171218',lw=(.72 if b else 1.45)*u,clip_on=False,zorder=3)
        word=['lower','higher'][i]
        condition=c.get('condition','')
        phrase = f'in {condition}: ' if condition else 'n = '
        if c.get('counts',True):
            pos = ([(478,186),(636,85)] if b else [(178,548),(472,548)])[i]
            g.txt(*pos,f'Sig. {word}\n{phrase}{sig.sum()}',color=colors[i],
                  weight='bold' if b and i else 'normal')
            if not b:
                g.txt([192,436][i],835,f'Non-Sig. {word}\n{phrase}{(bg & (x!=0)).sum()}',color=colors[i])
                sign=1 if i==0 else -1
                g.shape([([247,400][i]+v,547+sign*w) for v,w in
                        [(-7,-17),(7,-17),(7,2),(15,2),(0,17),(-15,2),(-7,2)]],colors[i])
    a.set_ylim(0,max(y.max()*1.22,.1))
    g.limits(a)
    for j,r in enumerate(rows):
        if not r.get('label'):
            continue
        boxed = not b and status[j]!='other'
        box = dict(fc='#eaf0df' if x[j]<0 else '#e3d5c1',ec='#182747',
                   boxstyle='square,pad=0.32',lw=1.45*u) if boxed else None
        manual=bool(r.get('label_x') and r.get('label_y'))
        dest=(number(r,'label_x'),number(r,'label_y')) if manual else (0,20*u)
        a.annotate(r['label'],(x[j],y[j]),xytext=dest,textcoords='data' if manual else 'offset points',
                   ha='center',va='center',fontsize=18.7*g.font,bbox=box,zorder=5,
                   arrowprops=dict(arrowstyle='-',shrinkA=0 if boxed else 2*u,shrinkB=0,lw=1.5*u))
    g.txt(613 if b else 325,442 if b else 906,c.get('xlabel','Log₂ FC ('+c.get('contrast','')+')'))
    g.txt(351 if b else 53,227 if b else 689,c.get('ylabel','-Log₁₀ ($P$-value)'),rotation=90)

def scatter(g):
    c=g.cfg
    a=g.ax(970,68,1233,404)
    x,y=np.array([(number(r,'x'),number(r,'y')) for r in g.rows()]).T
    a.scatter(x,y,s=(7.0*g.u)**2,lw=.62*g.u,facecolors=mpl.colors.to_rgba(c.get('color','#9c3b65'),.35),edgecolors='#151418')
    label=c.get('annotation','')
    if 'line' in c:
        a.plot(*np.array(c['line']).T,color='black',lw=2.3*g.u)
    elif c.get('fit',True) and len(x)>2 and np.ptp(x)>0 and np.ptp(y)>0:
        xx=np.array([x.min(),x.max()])
        a.plot(xx,np.polyval(np.polyfit(x,y,1),xx),color='black',lw=2.3*g.u)
        if 'annotation' not in c:
            label=f'Pearson r = {np.corrcoef(x,y)[0,1]:.3f}, n = {len(x)}'
    a.margins(y=.2)
    g.limits(a)
    g.txt(979,78,label,ha='left')
    g.txt(1101,450,c.get('xlabel','x'))
    g.txt(913,236,c.get('ylabel','y'),rotation=90)

def pathways(g):
    c=g.cfg
    a=g.ax(1331,105,1547,442,line=.98)
    rows=g.rows()
    n=len(rows)
    a.barh(np.arange(n),[neglog(r) for r in rows],height=.66,
           color=plt.get_cmap('Greys')(np.linspace(.42,.045,n)))
    a.set_ylim(n-.32,-.68)
    a.spines['bottom'].set_visible(False)
    a.spines['top'].set_visible(True)
    a.xaxis.tick_top()
    a.tick_params(length=5*g.u,pad=3*g.u)
    a.set_yticks([])
    g.limits(a)
    for i,row in enumerate(rows):
        a.text(.026,i,row['pathway'],transform=a.get_yaxis_transform(),va='center',
               fontsize=min(18.35,295/n)*g.font,clip_on=False)
    g.txt(1445,66,c.get('xlabel','-Log₁₀ ($P$-value)'))

def heatmap(g):
    c=g.cfg
    rows=g.rows()
    features=distinct(rows,'feature')
    groups=distinct(rows,'group')
    pairs=[(k,v) for k in groups for v in distinct([r for r in rows if r['group']==k],'sample')]
    values={(r['feature'],r['group'],r['sample']):number(r,'value') for r in rows}
    if len(values)!=len(rows):
        raise ValueError('Duplicate cell in heatmap')
    mat=np.array([[values[f,k,v] for k,v in pairs] for f in features])
    lo,hi=c.get('limits',[mat.min(),mat.max()])
    if lo==hi:
        lo,hi=lo-.5,hi+.5
    colors=c.get('palette',['#efefef','#8097b3','#874447'])
    palette=LinearSegmentedColormap.from_list('heat',colors)
    a=g.ax(727,606,1442,913,line=2)
    m=a.pcolormesh(mat,vmin=lo,vmax=hi,cmap=palette,edgecolors='#828282',linewidth=.72*g.u)
    a.invert_yaxis()
    a.spines[['top','right']].set_visible(True)
    a.set_xticks([])
    a.set_yticks(np.arange(len(features))+.5,labels=features)
    a.tick_params(length=0,pad=8*g.u,labelsize=min(18.7,256/len(features))*g.font)
    step=715/len(pairs)
    left=727
    for group in groups:
        right=left+step*sum(k==group for k,v in pairs)
        center=(right+left)/2
        gap=min(12,step*.42)
        g.line([(left+gap,598),(left+gap,588),(right-gap,588),(right-gap,598)],2.1)
        g.line([(center,588),(center,577)],2.1)
        g.txt(center,563,group)
        left=right
    cb=g.ax(1501,606,1561,912)
    ticks=np.linspace(lo,hi,6)
    g.fig.colorbar(m,cax=cb,ticks=ticks,format='%g')
    cb.tick_params(axis='y',direction='in',left=True,length=10*g.u,pad=12*g.u,labelsize=18.7*g.font)
    cb.spines['outline'].set_linewidth(1.95*g.u)
    g.txt(1532,589,c.get('scale_title','Scale'))

def microscopy(g):
    c=g.cfg
    rows,cols=c['rows'],c['columns']
    dy,dx=591/len(rows),360/len(cols)
    for j,title in enumerate(cols):
        x=434+dx*j
        colors=c.get('colors',['#669c41','#a0a0a0','#a60d16'])
        if title=='GFAP/DAPI':
            g.txt(x+dx*.55,1054,'GFAP/',ha='right',color='#a60d16')
            g.txt(x+dx*.55,1054,'DAPI',ha='left',color='#0035b1')
        else:
            g.txt(x+dx/2-2,1054,title,color=colors[j%len(colors)])
        for i in range(len(rows)):
            y=1066+dy*i
            g.picture(f'I_{i+1}_{j+1}',(x,y,x+dx-3,y+dy-4))
    for i,name in enumerate(rows):
        g.txt(418,1066+dy*(i+.5)-2,name,rotation=90)
    if 'blocks' in c and len(rows)>1:
        ys=[(1113,1156),(1234,1629)] if len(rows)==4 else [(1070,1066+dy-6),(1066+dy+5,1650)]
        for label,(t,b) in zip(c['blocks'],ys):
            g.line([(396,t),(396,b)])
            g.txt(375,(t+b)/2,label,rotation=90)

def receptors(g):
    g.picture('bbb',(831,1419,1060,1536))
    g.picture('astrocyte',(1071,1418,1285,1592))
    g.txt(984,1535,g.cfg['cells'][0])
    g.txt(1232,1512,g.cfg['cells'][1])
    for j,(l,r,box,zoom) in enumerate([
        (869,1011,(878,1605,1002,1680),(931,1527,959,1539)),
        (1095,1238,(1103,1605,1230,1683),(1153,1502,1176,1517))]):
        x,y,x2,y2=zoom
        g.line([(x,y),(x2,y),(x2,y2),(x,y2),(x,y)],.55)
        for x0,x1 in [(x,l),(x2,r)]:
            g.line([(x0,y2),(x1,1597)],.5,linestyle=':')
        g.line([(l,1597),(r,1597),(r,1684),(l,1684),(l,1597)],1)
        g.picture('receptor'+str(j+1),box)
        g.txt((l+r)/2,1620,g.cfg['receptors'][j])

# Plot box, vertical label position and first legend position.
BARS = {
 'H':((94,1471,299,1635),50,(103,1437)), 'J':((966,1125,1171,1290),900,(975,1053)),
 'K':((1386,1125,1591,1290),1335,(1395,1053)), 'M':((1385,1488,1590,1653),1334,(1393,1431)),
 'O':((360,1814,491,1993),310,None), 'Q':((892,1814,1023,1993),840,None),
 'S':((1448,1812,1579,1992),1396,None)}
BAR_COLORS={'O':['#698bb0','#cdd8e7','#003875'],
            'Q':['#8c66b2','#dbcde6','#36016d'],
            'S':['#fff7dc','#ffe1a1','#807608']}

def jitter(values, size, yspan, h, maxoffset):
    """Deterministic horizontal packing. Never jitter the measured y values."""
    offsets=[]
    candidates=[0]+[s*v for v in np.linspace(size/3,maxoffset,15) for s in (-1,1)]
    for i,y in enumerate(values):
        ys=(values[:i]-y)*h/yspan
        x=min(candidates,key=lambda d:np.maximum(0,size**2-(np.asarray(offsets)-d)**2-ys**2).sum())
        offsets.append(x)
    return offsets

def bars(g):
    k,c,u=g.key,g.cfg,g.u
    box,lx,legend=BARS[k]
    l,t,r,b=box
    if k=='J':g.picture('coronal',(819,1022,963,1112),optional=True)
    if k=='K':g.picture('brain',(1216,1019,1385,1129),optional=True)
    a=g.ax(*box,line=1.0)
    small=legend is None
    rows=g.rows()
    groups=distinct(rows,'group')
    n=len(groups)
    base=BAR_COLORS.get(k,['white','#b3b3b3','#87c1c0','#c1a087'])
    palette=c.get('colors',base[:2] if small else base)
    ink=c.get('ink',base[-1] if small else 'black')
    error=c.get('error','sem')
    if error not in ['sem','sd','none']:
        raise ValueError('error must be sem, sd or none')
    pointsets=[]
    for i,name in enumerate(groups):
        sub=[row for row in rows if row['group']==name]
        v=np.array([number(row,'value') for row in sub])
        err=np.std(v,ddof=1) if len(v)>1 else 0.
        if error=='sem':err/=np.sqrt(len(v))
        a.bar(i,v.mean(),width=.84 if small else .63,edgecolor='black',lw=1.65*u,
              color=palette[i%len(palette)])
        if error!='none' and err:
            a.errorbar(i,v.mean(),yerr=err,fmt='none',ecolor=ink if small and i==0 else 'black',
                       capsize=(11 if small else 8)*u,elinewidth=1.8*u,capthick=1.8*u,zorder=2)
        a.update_datalim(np.column_stack([np.full(len(v),i),v]))
        pointsets.append((sub,v))
    a.margins(y=.16)
    margin=.89 if small else .66
    a.set_xlim(-margin,n-1+margin)
    a.set_xticks(range(n),groups,rotation=48,ha='right',rotation_mode='default')
    a.tick_params(length=2.6*u,pad=4*u)
    a.tick_params(axis='x',labelsize=(17.4 if small else 18.7)*g.font,pad=(1.5 if small else 2)*u)
    g.limits(a)
    span=np.ptp(a.get_ylim())
    spacing=(r-l)/np.ptp(a.get_xlim())
    for i,(sub,v) in enumerate(pointsets):
        size=9 if small else 6.4
        offsets=jitter(v,size+1,span,b-t,spacing*.32)
        xs=[i+float(row.get('offset_px') or d)/spacing for row,d in zip(sub,offsets)]
        a.scatter(xs,v,marker='o' if small or i==0 else 's',s=(size*u)**2,
                  facecolors=ink if small and i else 'white',
                  edgecolors=ink if small and not i else 'black',lw=1.6*u,zorder=4)
    if legend and c.get('legend'):
        for j,title in enumerate(c['legend']):
            x,y=legend[0]+j*98,legend[1]
            g.fig.add_artist(Line2D([g.xy(x,y)[0]],[g.xy(x,y)[1]],marker='s' if j else 'o',
                 ms=15*u,mfc='white',mec='#102449' if j else 'black',mew=2.3*u,
                 transform=g.fig.transFigure))
            g.txt(x+16,y,title,ha='left')
    g.txt(lx,(b+t)/2,c.get('ylabel','Value'),rotation=90)
    # Comparison text is supplied by the analyst. No tests are inferred.
    for left,right,frac,label in c.get('comparisons',[]):
        x1,x2=groups.index(left),groups.index(right)
        trans=a.get_xaxis_transform()
        a.plot([x1+.03,x2-.03],[frac,frac],transform=trans,clip_on=False,color='black',lw=1.6*u)
        shift = (.18 if not small and x1==0 else (.09 if small else 0))
        a.text((x1+x2)/2+shift,frac+.013,label,transform=trans,clip_on=False,
               va='bottom',ha='center',fontsize=15*g.font)

def flow(g):
    c=g.cfg
    l,t,r,b={'N':(42,1776,259,1994),'P':(572,1776,787,1992),'R':(1123,1773,1339,1991)}[g.key]
    a=g.ax(l,t,r,b,tick=12.7,line=.7)
    a.spines[['top','right']].set_visible(True)
    rows=g.rows()
    gr=distinct(rows,'group')
    m=len(gr)
    tone,outline,dark={'N':('#5297cd','#03468b','#283e52'),
                       'P':('#9164b7','#40056a','#443052'),
                       'R':('#c5c535','#9e9614','#514f23')}[g.key]
    fills=c.get('colors',['#ccc',tone,dark])
    ymax=.5*(m+1)
    for i,label in enumerate(gr):
        x,h=np.array(sorted((number(r,'x'),number(r,'height')) for r in rows if r['group']==label)).T
        if len(x)<2 or np.any(h<0):
            raise ValueError('Flow curves require at least two bins and nonnegative heights')
        if c.get('normalize',True) and h.max()>0:
            h=h*.88/h.max()
        base=(m-i-1)*.5
        a.fill_between(x,base,base+h,color=fills[i%len(fills)],alpha=.63 if i!=2 else .46,lw=0,zorder=2*i+1)
        a.plot(x,base+h,color=['#aaa',outline,'#13131d'][min(i,2)],lw=g.u,zorder=2*i+2)
        a.text(.04,base+(.87 if i==0 else .40),label,fontsize=13*g.font,
               transform=a.get_yaxis_transform(),va='center',zorder=2*m+1)
    a.set_ylim(0,ymax)
    a.set_yticks([])
    a.margins(x=0)
    if c.get('log_x'):
        if any(number(row,'x')<=0 for row in rows):
            raise ValueError('log_x requires positive x')
        a.set_xscale('log')
    g.limits(a)
    if c.get('xticklabels') and not c.get('log_x'):
        minor=[]
        for left,right in zip(c['xticks'][:-1],c['xticks'][1:]):
            minor.extend(left+np.log10(np.arange(2,10))*(right-left))
        a.set_xticks(minor,minor=True)
        a.tick_params(which='minor',width=.95*g.u,length=3*g.u)
    g.txt((l+r)/2,2037,c.get('xlabel','Intensity'))

DRAW = {k:fn for letters,fn in [
    ('AG',workflow),('BE',volcano),('C',scatter),('D',pathways),('F',heatmap),
    ('HJKMOQS',bars),('I',microscopy),('L',receptors),('NPR',flow)] for k in letters}

def draw_panel(fig, key, project='.', bounds=(0,0,1,1), config=None):
    """Draw into (left, bottom, width, height) in figure fractions. Return the axes."""
    setup()
    cfg = read_config(project)[key] if config is None else config
    g=Panel(fig,key,project,cfg,bounds)
    _,_,_,_,lx,ly,tx,ty=LAYOUT[key]
    g.txt(lx,max(ly,16),cfg.get('letter',key),31,ha='left',weight='bold')
    g.txt(tx,ty,cfg.get('title',''),cfg.get('title_size',18.7),
          weight='bold',linespacing=1.19)
    try:
        DRAW[key](g)
    except (KeyError,ValueError,FileNotFoundError) as exc:
        raise ValueError(f'Panel {key} in {project}: {exc}') from exc
    return g.axes

