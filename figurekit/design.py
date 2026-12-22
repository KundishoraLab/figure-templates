"""Reusable drawing primitives. Coordinates are local, measured from the top left."""
import math
from matplotlib.lines import Line2D
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle, FancyBboxPatch
from matplotlib.ticker import NullLocator
import numpy as np

class Frame:
    def __init__(self,g,size=None):
        self.g=g
        self.spec=g.panel['params'].get('design') or {}
        self.w,self.h=size or self.spec['size']
        if min(self.w,self.h)<=0:raise ValueError('Canvas size must be positive')
        sx,sy=g.fig.get_size_inches()
        self.u=72*min(g.bounds[2]*sx/self.w,g.bounds[3]*sy/self.h)

    def rect(self,x,y,w,h):
        return x/self.w,1-(y+h)/self.h,w/self.w,h/self.h

    def pt(self,x,y):
        return self.g.rect(*self.rect(x,y,0,0))[:2]

    def text(self,x,y,label,size=19,**kw):
        kw.setdefault('ha','center')
        kw.setdefault('va','center')
        return self.g.fig.text(*self.pt(x,y),label,fontsize=self.u*size*self.g.opts['font_scale'],**kw)

    def line(self,points,width=1.4,color='#111111',style='-',arrow=False,head=14,z=2,capstyle=None):
        pts=[self.pt(*p) for p in points]
        if isinstance(style, list):
            style = (style[0], tuple(style[1]))
        kw=dict(transform=self.g.fig.transFigure,lw=width*self.u,color=color,ls=style,zorder=z)
        if arrow:
            self.g.fig.add_artist(FancyArrowPatch(pts[-2],pts[-1],arrowstyle='-|>',
                mutation_scale=self.u*head,shrinkA=0,shrinkB=0,**kw))
            pts.pop()
        if len(pts)>1:
            if capstyle:kw['solid_capstyle']=capstyle
            self.g.fig.add_artist(Line2D(*zip(*pts),**kw))

    def shape(self,kind,box,color='none',edge='none',width=1,z=2):
        l,b,w,h=self.g.rect(*self.rect(*box))
        kw=dict(fc=color,ec=edge,lw=width*self.u,zorder=z,transform=self.g.fig.transFigure)
        obj=(Ellipse((l+w/2,b+h/2),w,h,**kw) if kind=='ellipse' else
             Rectangle((l,b),w,h,**kw))
        self.g.fig.add_artist(obj)

    def heading(self):
        p=self.g.panel
        t=self.spec.get('title_at',[self.w*.54,27])
        l=self.spec.get('letter_at',[7,18])
        if not self.spec.get('letter_in_items'):
            self.text(*l,p['letter'],self.spec.get('letter_size',31),ha='left',weight='bold')
        self.text(*t,p['title'],self.spec.get('title_size',19.6),weight='bold',linespacing=1.2)

    def graphics(self):
        for it in self.spec.get('items',[]):
            kind=it['type']
            if kind=='image':
                if it.get('optional') and not self.g.panel['assets'].get(it['slot']):continue
                a=self.g.image(it['slot'],self.rect(*it['box']))
                a.set_zorder(it.get('z',1))
                if it.get('fit') == 'fill':
                    a.set_aspect('auto')
            elif kind=='text':
                text = self.text(*it['at'],it.get('text',''),it.get('size',19.5),color=it.get('color','#161616'),
                          ha=it.get('ha','center'), va=it.get('va','center'), weight=it.get('weight','normal'),
                          style=it.get('style','normal'),rotation=it.get('rotation',0),
                          rotation_mode='anchor',zorder=it.get('z',3),
                          **({'fontfamily':it['family']} if it.get('family') else {}))
                if it.get('outline') and it.get('text'):
                    from copy import copy
                    from matplotlib.patheffects import Stroke
                    halo=copy(text)
                    style=it['outline']
                    halo.set_zorder(text.get_zorder()-.05)
                    halo.set_path_effects([Stroke(linewidth=style['width']*self.u,foreground=style['color'])])
                    self.g.fig.add_artist(halo)
            elif kind=='line':
                self.line(it['points'],it.get('width',1.4),it.get('color','#161616'),
                          it.get('style','-'),it.get('arrow',False),it.get('head',14),z=it.get('z',2),capstyle=it.get('capstyle'))
            elif kind=='path':
                codes = [getattr(Path, code) for code in it['codes']]
                vertices = [self.pt(x, y) for x, y in it['vertices']]
                patch = PathPatch(Path(vertices, codes), transform=self.g.fig.transFigure,
                                  facecolor=it.get('color', 'none'), edgecolor=it.get('edge', 'none'),
                                  linewidth=it.get('width', 1)*self.u, zorder=it.get('z', 2))
                self.g.fig.add_artist(patch)
            elif kind=='roundrect':
                l,b,w,h=self.g.rect(*self.rect(*it['box']))
                r=it.get('radius',16)*self.u/(72*self.g.fig.get_figwidth())
                patch=FancyBboxPatch((l,b),w,h,boxstyle=f'round,pad=0,rounding_size={r}',
                         mutation_aspect=self.g.fig.get_figwidth()/self.g.fig.get_figheight(),
                         transform=self.g.fig.transFigure,fc='none',ec=it.get('edge','#7894bb'),
                         lw=self.u*it.get('width',2.8))
                self.g.fig.add_artist(patch)
            elif kind in ('ellipse','rect'):
                self.shape(kind,it['box'],it.get('color','none'),it.get('edge','none'),it.get('width',1),z=it.get('z',2))
            else:raise ValueError(f'Unknown graphic primitive {kind}')

    def finish(self,a):
        d=self.spec
        for axis in ('x','y'):
            ticks=d.get(axis+'ticks')
            if ticks is not None:
                getattr(a,'set_'+axis+'ticks')(ticks,labels=d.get(axis+'labels'))
                getattr(a,axis+'axis').set_minor_locator(NullLocator())
            xy=d.get(axis+'label_at')
            if xy:
                getattr(a,'set_'+axis+'label')('')
                self.text(*xy,self.g.opts.get(axis+'label',''),d.get('label_size',20),
                          rotation=0 if axis=='x' else 90)
        if d.get('frame'):
            for spine in a.spines.values():spine.set_visible(True)
        for spine in a.spines.values():
            spine.set_linewidth(d.get('spine_width',1)*self.u)
            spine.set_edgecolor(d.get('spine_color','#222222'))
        a.tick_params(labelsize=self.u*d.get('tick_size',16)*self.g.opts['font_scale'],
                      length=d.get('tick_length',5)*self.u,width=.9*self.u,
                      pad=d.get('tick_pad',5)*self.u)
        if 'xtick_size' in d:a.tick_params(axis='x',labelsize=d['xtick_size']*self.u*self.g.opts['font_scale'])
        if 'pair_pad' in d:a.tick_params(axis='x',pad=d['pair_pad']*self.u)
        self.g.limits(a)

def clean_design(d):
    """Retain furniture and image slots. Remove annotations, labels, ticks and curves."""
    keep={'size','plot','title_at','letter_at','title_size','letter_size','tick_size','tick_length',
          'tick_pad','frame','label_size','xlabel_at','ylabel_at','spine_color','spine_width',
          'font_size','count_positions','colorbar','diagram','tile_box','tile_gap','xtick_size',
          'pair_left','pair_pad','legend_size','legend_at','key_at','key_step','key_dot','facet_boxes'}
    out={k:v for k,v in d.items() if k in keep}
    items=[]
    for item in d.get('items',[]):
        if item['type']=='image':
            items.append(item)
        elif item['type']=='text' and item.get('placeholder'):items.append({**item,'text':''})
        elif d.get('diagram'):
            if item['type']=='text':items.append({**item,'text':''})
            elif not item.get('study_mark'):items.append(item)
    if items:out['items']=items
    return out
