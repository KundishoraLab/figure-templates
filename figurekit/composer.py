"""Template reuse and conservative whitespace-based layout proposals."""
from copy import deepcopy
from itertools import groupby
import numpy as np
from PIL import Image
from .model import VERSION, REGISTRY, validate, decode_image

def reset_panel(panel):
    """Make a draft. Retain style only, including the original profile if selected."""
    p=deepcopy(panel)
    keep={'bracket_slots','count_layout','count_arrows','count_size','header_y','top_labels','label_layout','label_scale',
          'tint_boxes','bar_style','first_fill','point_fills','point_edges','pair_base','orientation','single_width','font_scale','title_size','palette','color','opacity','rotation','marker_size',
          'style','markers','down','up','other','grid','points','boxed','colors','ink',
          'low','middle','high','fade','size','thresholds','counts','overlap','label_mode','top_axis',
          'edge','highlight','annotated','grouped','density','log_x','log_y','legend',
          'mean_marker','jitter_width','box_width','point_style','colorbar','ring_labels','show_four',
          'node_size','source_color','middle_color','link_color','marker_edge','edge_width',
          'paired','pair_width','pair_spacing','pair_ticks','control_ink','second_fill',
          'bracket_size','view','encoding','gradient','equal_aspect','raster_points','error','other_size','fit','pearson','bar_height','left_color','right_color','bandwidth','ink_colors','marker_fill','value_labels'}
    p.update(source='draft',title='',data=[],assets={},
             params={k:v for k,v in p['params'].items() if k in keep})
    if panel['source']=='reference' and panel['params'].get('brackets') and panel['kind']=='bars':
        # Keep the shape of brackets. Remove test text, subject labels and numerical values.
        paired=panel['params'].get('paired')
        keys=list(dict.fromkeys((r['group'],r['series']) if paired else r['group'] for r in panel['data']))
        links=[]
        for c in panel['params']['brackets']:
            link={k:c[k] for k in ['height','foot_left','foot_right','dx_left','dx_right','text_shift'] if k in c}
            for k in ['left','right']:link[k]=keys.index(tuple(c[k]) if paired else c[k])
            links.append(link)
        p['params']['bracket_slots']=dict(n_bars=len(keys),links=links)
    if not isinstance(p['params'].get('legend'),bool):p['params'].pop('legend',None)
    if panel['params'].get('design'):
        from .design import clean_design
        p['params']['design']=deepcopy(clean_design(panel['params']['design']))
    if p['kind']=='image_grid' and p['params'].get('design',{}).get('tile_box'):
        for k,prefix in [('rows','Group'),('columns','Channel')]:
            p['params'][k]=[f'{prefix} {i+1}' for i in range(len(panel['params'][k]))]
    if p['kind']=='serial_sections':
        layout=deepcopy(panel['params'].get('layout', {}))
        for key in ['printed_endpoints','printed_selected']:
            layout.pop(key,None)
        p['params']['layout']=layout
        if 'plane_opacity' in panel['params']:
            p['params']['plane_opacity']=panel['params']['plane_opacity']
    style_options={
        'dot_matrix':('max_diameter','min_diameter','size_scale','color_by','limits'),
        'venn3':('geometry','region_colors'),
        'heatmap':('matrix_only',),
        'line':('trace_only','transpose','stroke'),
    }
    for key in style_options.get(p['kind'],()):
        if key in panel['params']:p['params'][key]=deepcopy(panel['params'][key])
    p.pop('digest',None)
    key=p.get('profile')
    if key:
        if key in 'AG':p['params'].update(groups=['Control','Test'],reagent='Sample',route='')
        if key=='I':p['params'].update(rows=['Control','Test'],columns=['Channel 1','Merge'])
        if key=='L':p['params'].update(cells=['Cell A','Cell B'],receptors=['Target A','Target B'])
        if key in 'BE':p['params'].update(contrast='Test/Control',counts=True)
    return p

def template(doc):
    out={**doc,'kit_version':VERSION,'assets':{},'reference':None,'notes':'','name':doc['name']+' template',
         'panels':[reset_panel(p) for p in doc['panels']]}
    for p in out['panels']:
        p.pop('reference_box',None)
    return validate(out)

def regions(doc):
    """Propose rectangles at wide uninterrupted gutters. Never classify or digitize."""
    validate(doc)
    rgba=decode_image(doc['reference'])
    img=Image.fromarray(rgba)
    img.thumbnail((1100,1100))
    a=np.asarray(img)
    mask=(np.min(a[:,:,:3],axis=2)<212)&(a[:,:,3]>32)
    h,w=mask.shape
    # Disregard dark screenshot borders.
    mask[:, :max(1,w//200)]=False
    mask[:, w-max(1,w//200):]=False
    def split(x,y,r,b,depth=0):
        area=mask[y:b,x:r]
        options=[]
        for axis,full,design in [(0,w,doc['width']),(1,h,doc['height'])]:
            occupied=area.any(axis=axis)
            start=0
            for flag,items in groupby(occupied):
                length=sum(1 for _ in items)
                mid=start+length//2
                minimum=max(22*full/design,.10*full)
                if (not flag and length>=max(4,.011*full) and start>=minimum
                        and len(occupied)-start-length>=minimum):
                    options.append((length/full,axis,mid))
                start+=length
        if not options or depth>=5:
            return [(x,y,r,b)]
        _,axis,mid=max(options)
        if axis==0:
            return split(x,y,x+mid,b,depth+1)+split(x+mid,y,r,b,depth+1)
        return split(x,y,r,y+mid,depth+1)+split(x,y+mid,r,b,depth+1)
    boxes=[]
    for x,y,r,b in split(0,0,w,h):
        sx,sy=doc['width']/w,doc['height']/h
        boxes.append([round(x*sx),round(y*sy),round(r*sx)-round(x*sx),round(b*sy)-round(y*sy)])
    return sorted(boxes,key=lambda v:(v[1],v[0]))

def match_layout(doc, candidates=None):
    """Match the *same whole image*, even at another resolution. Never imports data.

    Pass an iterable of saved documents to match your own layouts. A new figure
    with different content needs manual classification even if its design is similar.
    """
    from .model import EXAMPLES, load
    if not doc.get('reference'):
        return None
    def thumbnail(uri):
        arr=decode_image(uri)
        rgba=Image.fromarray(arr).resize((144,144),resample=Image.Resampling.LANCZOS)
        bg=Image.new('RGB',rgba.size,'white')
        bg.paste(rgba,mask=rgba.getchannel('A'))
        return np.asarray(bg,dtype=float)
    target=thumbnail(doc['reference'])
    if candidates is None:
        candidates=(load(path) for path in sorted(EXAMPLES.glob('*.json')))
    for sample in candidates:
        if not sample.get('reference') or not sample.get('panels'):continue
        sx=doc['width']/sample['width']
        sy=doc['height']/sample['height']
        if abs(sx/sy-1)>.015:continue
        if np.mean(abs(target-thumbnail(sample['reference'])))>2.5:continue
        panels=template(sample)['panels']
        for p in panels:
            p['box']=[v*(sx if i%2==0 else sy) for i,v in enumerate(p['box'])]
            p['reference_box']=list(p['box'])
        if any(min(p['box'][2:])<20 for p in panels):continue
        return dict(match=sample['name'],panels=panels)
    return None

def demo_rows(p):
    """Adapt synthetic examples to optional grouped/log axes. Never modify real rows."""
    from .model import records
    rows=deepcopy(REGISTRY[p['kind']].example)
    opts=p.get('params',{})
    if p['kind']=='volcano' and opts.get('count_layout')=='header':
        for j,r in enumerate(rows):r['name']=f'Hit {j+1}'
    if p['kind']=='bars' and opts.get('paired'):
        groups={g:f'Type {j+1}' for j,g in enumerate(dict.fromkeys(r['group'] for r in rows))}
        rows=[{**r,'group':groups[r['group']],'series':name,'value':r['value']*m} for r in rows
              for name,m in [('Ctrl',.32),('Test',1)]]
    if p['kind']=='scatter' and opts.get('view') in ('embedding','quadrants'):
        for i,r in enumerate(rows):
            r['group']='Set A' if i%2 else 'Set B'
            if opts.get('view')=='quadrants':r['facet']='Plot 1' if i%4<2 else 'Plot 2'
            elif opts.get('encoding')=='continuous':r['value']=abs(r['y'])
    if p['kind']=='scatter' and opts.get('grouped'):
        for i,r in enumerate(rows):r['group']='Set A' if i%2 else 'Set B'
    if p['kind'] in ('line','scatter','ridges') and opts.get('log_x'):
        for r in rows:r['x']=round(10**(2+.25*float(r['x'])),5)
    return records(rows)

def extract(doc,letter,*,clean=False,pad=8):
    """Copy a unique letter into a standalone page. clean=True returns an empty draft."""
    from math import ceil
    from .model import project
    validate(doc)
    hit=[p for p in doc['panels'] if p['letter']==letter]
    if len(hit)!=1:raise ValueError('Select a unique panel letter')
    if type(pad) is not int or pad<0:raise ValueError('pad must be a nonnegative integer')
    group=hit[0].get('panel_group')
    parts=[p for p in doc['panels'] if p.get('panel_group')==group] if group else hit
    left=min(p['box'][0] for p in parts)
    top=min(p['box'][1] for p in parts)
    w=max(p['box'][0]+p['box'][2] for p in parts)-left
    h=max(p['box'][1]+p['box'][3] for p in parts)-top
    width,height=max(120,ceil(w)+2*pad),max(120,ceil(h)+2*pad)
    out=project(doc['name']+' '+str(letter),width,height)
    out['notes']='' if clean else doc.get('notes','')
    for item in parts:
        p=reset_panel(item) if clean else deepcopy(item)
        p.pop('reference_box',None)
        p['box'][0]+=(width-w)/2-left
        p['box'][1]+=(height-h)/2-top
        out['assets'].update({key:doc['assets'][key] for key in p['assets'].values()})
        out['panels'].append(p)
    return validate(out)
