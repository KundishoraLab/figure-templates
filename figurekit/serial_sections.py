"""Serial section display, driven by one inventory row per physical section."""
from collections import defaultdict
import math
import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Polygon
from matplotlib.textpath import TextToPath
from matplotlib.transforms import Affine2D

from .design import Frame
from .model import Field, decode_image, register


def summarize(rows):
    """Validate one group, order its primary series, and count independent replicates."""
    keys = [(r['specimen_id'], r['section_id']) for r in rows]
    if len(set(keys)) != len(keys):
        raise ValueError('Each specimen and section ID combination must be unique')
    if any(not all(r.get(k) for k in ('section_id', 'specimen_id', 'orientation', 'role')) for r in rows):
        raise ValueError('Section ID, specimen ID, orientation and role are required')
    if any(r['role'] not in ('primary', 'replicate') for r in rows):
        raise ValueError('Role must be primary or replicate')
    primary = sorted((r for r in rows if r['role'] == 'primary'), key=lambda r: float(r['order']))
    if not primary:
        raise ValueError('Assign a primary series')
    order = [float(r['order']) for r in primary]
    if not all(map(math.isfinite, order)) or len(order) != len(set(order)):
        raise ValueError('Primary section order must be finite and unique')
    if len({(r['specimen_id'], r['orientation']) for r in primary}) != 1:
        raise ValueError('Select one primary specimen and orientation per row of the figure')
    extras = defaultdict(list)
    for r in rows:
        if r['role'] == 'replicate':
            extras[r['orientation']].append(r['specimen_id'])
    summary = [dict(orientation=primary[0]['orientation'], n=len(primary), replicas=0)]
    for orientation, specimens in extras.items():
        summary.append(dict(orientation=orientation, n=len(specimens), replicas=len(set(specimens))))
    return primary, summary


def _summary_text(frame, layout, summary, gap, scale):
    x, y = layout['summary_at']
    size = layout.get('text_size', 24.37)
    color = '#595857'
    prop = FontProperties(size=size, weight='bold')
    metrics = TextToPath()
    for i, item in enumerate(summary):
        n, orientation, replicas = item['n'], item['orientation'], item['replicas']
        unit = 'section' if n == 1 else 'sections'
        if replicas:
            word = 'replicate' if replicas == 1 else 'replicates'
            runs = [('+ ', color), (str(n), '#191715'), (f' {orientation} {unit} from {replicas} {word}', color)]
        else:
            runs = [(str(n), 'black'), (f' {orientation} {unit}', color)]
            if gap not in ('', None):
                if not math.isfinite(float(gap)) or float(gap) <= 0:
                    raise ValueError('Section gap must be positive')
                runs += [(' / ', color), (f'{float(gap):g}', 'black'), (' µm', color)]
        left = x
        for value, ink in runs:
            frame.text(left, y+i*layout.get('line_spacing',29.25), value, size,
                       color=ink, weight='bold', va='baseline', ha='left', zorder=7)
            left += metrics.get_text_width_height_descent(value, prop, False)[0]*scale


def _plane(ax, box, art, slope, z, alpha):
    """Slant a source image and its backing plane together in top-left coordinates."""
    x,y,w,h = box
    rise = w*slope
    shape = [[x,y+rise], [x+w,y], [x+w,y+h], [x,y+h+rise]]
    ax.add_patch(Polygon(shape, closed=True, facecolor='#e7e9e9', edgecolor='none', alpha=alpha, zorder=z))
    if art is not None:
        transform = Affine2D.from_values(w, -rise, 0, h, x, y+rise) + ax.transData
        ax.imshow(art, extent=(0,1,1,0), origin='upper', transform=transform,
                  interpolation='nearest', aspect='auto', alpha=alpha, zorder=z+.01)


@register('serial_sections', 'Serial sections with a lifted section', 'Spatial atlas',
          columns='', description='One physical section per row. Columns: section_id, specimen_id, '
          'orientation, role, order, coordinate, image_slot. The primary series determines display order.',
          aliases=('section stack','serial atlas','tissue section montage'),
          params={'layout': Field('json', {}, 'Top-left design geometry and editable annotation anchors'),
                  'gap_um': Field('json', None, 'Nominal inter-section spacing in micrometres'),
                  'selected_id': Field('text', '', 'Primary section to lift'),
                  'axis_prefix': Field('text', '', 'Coordinate label'),
                  'published_summary': Field('json', None, 'Printed aggregates, for a reference reconstruction only'),
                  'plane_opacity': Field('number', .82, 'Opacity of serial planes', low=.1, high=1)},
          slots=('icon','stack','highlight'),
          example=({'section_id':'s01','specimen_id':'A','orientation':'coronal','role':'primary','order':'1','coordinate':'0','image_slot':''},
                   {'section_id':'s02','specimen_id':'A','orientation':'coronal','role':'primary','order':'2','coordinate':'0.1','image_slot':''}))
def serial_sections(g):
    opt = g.opts
    L = opt['layout']
    width, height = L.get('size', (g.width,g.height))
    defaults = dict(size=[width,height], border=[3,height*.18,width-6,height*.8],
                    summary_at=[width*.06,height*.3], text_size=height*.06,
                    line_spacing=height*.08, stack_box=[width*.03,height*.56,width*.94,height*.34],
                    highlight_box=[width*.42,height*.02,width*.13,height*.40],
                    icon_box=[8,height*.21,width*.05,height*.18], selected_at=[width*.56,height*.12],
                    axis_start=[width*.8,height*.14],axis_end=[width*.998,height*.14],
                    arrow=[[width*.91,height*.115],[width*.95,height*.115]])
    L = {**defaults, **L}
    f = Frame(g, L['size'])
    f.shape('rect', L['border'], edge='#231916', width=2.8,z=0)
    bound = g.panel['assets']
    def image_slot(key, box, z):
        if key in bound:
            a = g.image(key, f.rect(*box))
            a.set_zorder(z)
            a.set_aspect('auto')
    summary = opt['published_summary']
    ends = ['', '']
    selected = ''
    if summary is not None:
        if g.panel['source'] != 'reference' or g.rows:
            raise ValueError('Printed aggregates are available only on an unmodified reference panel')
        image_slot('stack', L['stack_asset_box'], 1)
        image_slot('highlight', L['highlight_asset_box'], 2)
        ends = L['printed_endpoints']
        selected = L['printed_selected']
    elif g.rows:
        primary, summary = summarize(g.rows)
        ends = [primary[0].get('coordinate',''), primary[-1].get('coordinate','')]
        ids = [r['section_id'] for r in primary]
        selected_id = opt['selected_id']
        if selected_id and selected_id not in ids:
            raise ValueError('Selected section must belong to the primary series')
        ax = g.axes(0,0,1,1)
        ax.set(xlim=(0,width),ylim=(height,0))
        ax.set_axis_off()
        ax.set_zorder(1)
        ax.patch.set_visible(False)
        x,y,w,h = L['stack_box']
        pw = min(L.get('plane_width',w*.10),w)
        hide = ids.index(selected_id) if selected_id else -1
        positions = np.linspace(x,x+w-pw,len(primary))
        if 0 < hide < len(primary)-1:
            hx,_,hw,_=L['highlight_box']
            center = np.clip(hx+(hw-pw)/2,x,x+w-pw)
            positions[:hide+1]=np.linspace(x,center,hide+1)
            positions[hide:]=np.linspace(center,x+w-pw,len(primary)-hide)
        for j in range(len(primary)):
            r = primary[j]
            slot = r.get('image_slot','')
            art = decode_image(g.doc['assets'][bound[slot]]) if slot else None
            if j == hide:
                selected = r.get('coordinate','')
                continue
            left = positions[j]
            _plane(ax,[left,y,pw,h],art,.52,len(primary)-j,opt['plane_opacity'])
        if hide >= 0:
            slot = primary[hide].get('image_slot','')
            art = decode_image(g.doc['assets'][bound[slot]]) if slot else None
            _plane(ax,L['highlight_box'],art,.14,len(primary)+2,1)
    image_slot('icon',L['icon_box'],4)
    _summary_text(f,L,summary or [],opt['gap_um'],opt['font_scale'])
    fontsize=L['text_size']
    for value, anchor, align in [(selected,L['selected_at'],'left'),
                                 (' '.join(filter(None,[opt['axis_prefix'],str(ends[0])])) if ends[0]!='' else '',L['axis_start'],'left'),
                                 (ends[-1],L['axis_end'],'right')]:
        f.text(*anchor,str(value),fontsize,ha=align,va='baseline',color='black',zorder=7)
    a,b=L['arrow']
    f.line([a,[b[0]-8,b[1]]],width=3,color='black',z=6)
    pts=[b,[b[0]-15,b[1]-6],[b[0]-11.5,b[1]],[b[0]-15,b[1]+6]]
    g.fig.add_artist(Polygon([f.pt(*p) for p in pts],closed=True,transform=g.fig.transFigure,
                             facecolor='black',edgecolor='none',zorder=6))
