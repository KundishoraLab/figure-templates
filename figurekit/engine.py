"""The drawing context is local to a panel. Project boxes use a top-left origin."""
from io import BytesIO
from pathlib import Path
from copy import deepcopy
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.ticker import MaxNLocator

from .model import REGISTRY, validate, decode_image, records
from . import _paper
from .design import Frame

class Context:
    def __init__(self, fig, doc, panel):
        self.fig,self.doc,self.panel=fig,doc,panel
        self.helper=REGISTRY[panel['kind']]
        self.rows=records(panel['data'])
        self.opts={k:deepcopy(v.default) for k,v in self.helper.params.items()}
        self.opts.update(panel['params'])
        x,y,w,h=panel['box']
        self.width,self.height=w,h
        self.bounds=(x/doc['width'],(doc['height']-y-h)/doc['height'],w/doc['width'],h/doc['height'])
        # Typographic scaling follows the smaller dimension to fit narrow/tall panels.
        self.unit=min(w/440,h/330)*fig.get_figwidth()*72/doc['width']
        self.frame=None
        self.primary=None
        if panel['params'].get('design'):
            self.frame=Frame(self)
            self.unit=self.frame.u
        size=self.frame.spec.get('font_size',18) if self.frame else 15
        self.font=size*self.unit*self.opts['font_scale']

    def plot(self,*rect):
        if self.frame and self.frame.spec.get('plot'):
            rect=self.frame.rect(*self.frame.spec['plot'])
        self.primary=self.axes(*rect)
        return self.primary

    def rect(self,left,bottom,width,height):
        x,y,w,h=self.bounds
        return x+left*w,y+bottom*h,width*w,height*h

    def text(self,x,y,text,size=1,**kwargs):
        kwargs.setdefault('ha','center')
        kwargs.setdefault('va','center')
        return self.fig.text(*self.rect(x,y,0,0)[:2],text,fontsize=size*self.font,**kwargs)

    def heading(self):
        self.text(.022,.928,self.panel.get('letter',''),1.65,ha='left',weight='bold')
        self.text(.54,.921,self.panel.get('title',''),1.28,weight='bold')

    def axes(self,left=.16,bottom=.18,width=.78,height=.63):
        a=self.fig.add_axes(self.rect(left,bottom,width,height))
        a.spines[['top','right']].set_visible(False)
        for spine in a.spines.values():spine.set_linewidth(1.25*self.unit)
        a.tick_params(labelsize=self.font*.94,length=4*self.unit,pad=3*self.unit,width=self.unit)
        a.xaxis.set_major_locator(MaxNLocator(5))
        a.yaxis.set_major_locator(MaxNLocator(5))
        a.set_xlabel(self.opts.get('xlabel',''),fontsize=1.12*self.font,labelpad=6*self.unit)
        a.set_ylabel(self.opts.get('ylabel',''),fontsize=1.12*self.font,labelpad=6*self.unit)
        return a

    def limits(self,a):
        for axis in ('x','y'):
            limits=self.opts.get(axis+'lim')
            if limits is not None:
                import math
                if len(limits)!=2 or not all(math.isfinite(n) for n in limits) or limits[0]>=limits[1]:
                    raise ValueError(f'{axis}lim requires [minimum, maximum]')
                if getattr(a, 'get_'+axis+'scale')()=='log' and limits[0]<=0:
                    raise ValueError('Log axis limits must be positive')
                getattr(a,'set_'+axis+'lim')(limits)

    def image(self,slot,rect):
        name=self.panel.get('assets',{}).get(slot)
        if not name or name not in self.doc['assets']:
            raise ValueError(f'Assign an image to "{slot}"')
        a=self.axes(*rect)
        a.set_axis_off()
        a.imshow(decode_image(self.doc['assets'][name]),interpolation='none')
        return a

    def original(self,key):
        """Pass only this panel's explicit asset bindings and data to the old style."""
        p=self.panel
        imgs={slot+'.png':self.doc['assets'][name] for slot,name in p['assets'].items()}
        args={**p['params'],'letter':p['letter'],'title':p['title'],
              'records':self.rows,'_images':imgs}
        return _paper.draw_panel(self.fig,key,bounds=self.bounds,config=args)

def build(doc, *, preview=False, width_inches=None):
    """Return an editable Matplotlib Figure. Incomplete panels only render in preview."""
    validate(doc)
    w,h=doc['width'],doc['height']
    fw=w/220 if width_inches is None else width_inches
    if not 0<fw<=60 or fw*h/w>60:
        raise ValueError('Invalid physical dimensions')
    if not preview and not doc['panels']:
        raise ValueError('Add at least one panel')
    fig=Figure(figsize=(fw,fw*h/w),layout='none',facecolor='white')
    FigureCanvasAgg(fig)
    with mpl.rc_context():
        _paper.setup()
        for idx,p in enumerate(doc['panels']):
            g=Context(fig,doc,p)
            label=p.get('letter') or str(idx+1)
            if p['source']=='draft':
                if not preview:
                    raise ValueError(f'Panel {label} is a draft. Supply inputs and activate it.')
                g.heading()
                g.text(.5,.49,'Draft · '+g.helper.label,color='#526276')
                continue
            try:
                if g.helper.columns and not g.rows and not g.opts.get('source_cloud'):
                    raise ValueError('Empty data table. Expected '+g.helper.columns)
                if p.get('profile'):
                    g.original(p['profile'])
                else:
                    if g.frame:
                        g.frame.heading()
                    elif p['kind'] not in ('workflow','receptors'):
                        g.heading()
                    if not (g.frame and g.frame.spec.get('diagram') and p['kind'] in ('workflow','image_grid')):
                        g.helper.draw(g)
                    if g.frame:
                        if g.primary is not None:g.frame.finish(g.primary)
                        g.frame.graphics()
            except Exception as e:
                raise ValueError(f'Panel {label} ({p["kind"]}): {e}') from e
    return fig

def render(doc,fmt='pdf',*,dpi=440,preview=False,width_inches=None):
    """Return PDF, SVG or PNG bytes. The tracing overlay is never drawn."""
    if fmt not in ('pdf','svg','png') or not 20<=dpi<=1200:
        raise ValueError('Use pdf, svg or png and DPI between 20 and 1200')
    with mpl.rc_context():
        _paper.setup()
        fig=build(doc,preview=preview,width_inches=width_inches)
        try:
            px=fig.get_size_inches()*dpi
            if max(px)>26000 or px.prod()>75000000:
                raise ValueError('Reduce DPI or physical size for this export')
            buf=BytesIO()
            fig.savefig(buf,format=fmt,dpi=dpi,facecolor='white')
            return buf.getvalue()
        finally:
            fig.clear()

def export(doc,path,**kwargs):
    """Write one figure in the format indicated by its suffix."""
    path=Path(path)
    blob=render(doc,path.suffix[1:].lower(),**kwargs)
    path.write_bytes(blob)
    return path
