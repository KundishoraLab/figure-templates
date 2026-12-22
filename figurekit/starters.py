"""Reusable layout recipes. Demos contain only synthetic measurements."""
from copy import deepcopy
import numpy as np
from .model import project, panel, example, validate, records
from .composer import demo_rows, reset_panel

# Each token selects a panel style. Rows share available width.
_RECIPES = {
    'volcano': ('Annotated volcano', [['hits']]),
    'illustrated': ('Volcano with illustration', [['illustrated']]),
    'contrasts': ('Two contrasts', [['hits','hits2']]),
    'discovery': ('Discovery and pathways', [['hits','pathways'],['heatmap','scatter']]),
    'replication': ('Discovery and replication', [['hits','hits2'],['scatter','forest']]),
    'features': ('Cell groups and features', [['types','status'],['feature1','feature2']]),
    'flow': ('Flow distributions and summaries', [['ridge','bars'],['ridge2','bars2']]),
    'paired': ('Three paired comparisons', [['pairs','pairs','pairs']]),
    'microscopy': ('Image grid and quantification', [['tiles','bars']]),
    'outcomes': ('Group effects and intervals', [['bars','distribution'],['forest','scatter']])
}

def starters():
    """Return starter keys and readable names. No files or network needed."""
    return {key:title for key,(title,_) in _RECIPES.items()}

def _style(token,box,letter):
    title=dict(hits='Differential abundance',hits2='Second contrast',
        illustrated='Differential abundance',pathways='Enriched pathways',heatmap='Feature profiles',
        scatter='Association',forest='Estimates and intervals',distribution='Group distributions',
        types='Cell groups',status='Cell status',feature1='Feature 1',feature2='Feature 2',
        ridge='Signal distributions',ridge2='Second signal',bars='Group comparison',bars2='Second comparison',
        pairs='Paired comparison '+letter,tiles='Image channels')[token]
    style={}
    kind=token
    def frame(w,h,ax,**kw):
        return dict(size=[w,h],plot=ax,title_at=[w*.53,30],letter_at=[12,30],
                    letter_size=33,title_size=23,font_size=18,tick_size=15,**kw)
    if token in ('hits','hits2','illustrated'):
        kind='volcano'
        style=dict(count_layout='header',counts=True,count_arrows=True,ring_labels=True,
                   show_four=True,thresholds=True,top_labels=4,tint_boxes=True,label_layout='rails',
                   label_scale=.86,marker_size=9,other_size=8,opacity=.63,edge_width=.45,
                   down='#127D82',up='#9E2554',other='#B8C0C7',
                   design=frame(650,520,[78,67,540,382],ylabel_at=[20,267],xlabel_at=[342,494]))
        if token=='hits2':style.update(down='#547C31',up='#95510A')
        if token=='illustrated':
            style['design'].update(plot=[78,168,540,279],items=[
                dict(type='image',slot='illustration',optional=True,box=[90,56,126,104]),
                dict(type='text',at=[411,107],text='',size=19,placeholder=True)])
            style.update(top_labels=3,label_scale=.79,header_y=.954)
    elif token in ('ridge','ridge2'):
        kind='ridges'
        style=dict(design=frame(500,420,[68,76,396,272],frame=True,xlabel_at=[268,390]),
                   palette=['#b6bdc6','#718baf','#2d7777'] if token=='ridge' else ['#c4c9d1','#9081b1','#61468e'])
    elif token in ('bars','bars2','pairs'):
        kind='bars'
        f=frame(500,420,[91,145,375,197],ylabel_at=[28,242],xtick_size=17)
        style=dict(bar_style='outlined',rotation=25,marker_size=8,design=f,
                   palette=['#eef3f4','#8ac4c3','#547fa2'] if token=='bars' else ['#f4f3f7','#a293c4','#77639a'])
        slots=[dict(left=0,right=1,height=1.04,foot_left=.95,foot_right=.95),
               dict(left=0,right=2,height=1.22,foot_left=1.19,foot_right=1.19)]
        if token=='pairs':
            f.update(legend_at=[[150,73],[295,73]],pair_pad=12)
            style.update(paired=True,pair_base=True,first_fill='#d1e4bc',palette=['#b5b0d6'],
                         pair_spacing=.43,pair_width=.37)
            slots=[dict(left=i,right=i+1,height=1.04,foot_left=.93,foot_right=.93) for i in (0,2,4)]
        style['bracket_slots']={'n_bars':6 if token=='pairs' else 3,'links':slots}
    elif token=='tiles':
        kind='image_grid'
        style=dict(rows=['Group 1','Group 2','Group 3'],columns=['Signal 1','Signal 2','Merge'],
                   design=frame(530,424,[0,0,500,400],tile_box=[62,100,442,304],tile_gap=[4,4]))
    elif token in ('types','status','feature1','feature2'):
        kind='scatter'
        style=dict(view='embedding',marker_size=4.7,opacity=.88,legend=True,
                   palette=['#5083ad','#ebac59','#8d70a7','#428c80','#b44954','#62608d',
                            '#ad873c','#496c54','#884c87','#e2929e','#72925f','#885751'],
                   encoding='continuous' if token.startswith('feature') else 'category',
                   design=frame(525,420,[16,74,323,304],key_at=[368,151],key_step=35,
                                colorbar=[405,150,22,179]))
    elif token=='distribution':style=dict(style='box',points=True)
    elif token=='pathways':style=dict(top_axis=True,label_mode='inside')
    return panel(kind,box,letter=letter,params=style,source='draft',title=title)

def _demo(doc,p,token,seed):
    rng=np.random.default_rng(seed)
    opt=p['params']
    p.update(source='synthetic',data=demo_rows(p))
    if p['kind']=='volcano':
        vals=rng.normal(0,.99,580)
        h=abs(vals)*rng.uniform(.4,2.38,len(vals))
        p['data']=records(dict(name=f'G{i:03}',log2fc=round(v,4),neglog10p=round(y,4))
                          for i,(v,y) in enumerate(zip(vals,h)))
        opt.update(min_abs_fc=.58,condition='Test',xlabel='Log₂ FC (Test / Control)',ylabel='−Log₁₀ P')
        if token=='illustrated':
            # Use only the bundled CC0 icon in this optional example.
            from pathlib import Path
            from .model import embed
            icon=Path(__file__).parent/'icons'/'protein.png'
            doc['assets']['icon']=embed(icon)
            p['assets']['illustration']='icon'
            opt['design']['items'][1]['text']='Protein abundance\nTest versus control'
    elif p['kind']=='bars':
        # Neutral labels show the available geometry without simulated P values.
        opt['slot_labels']=['Test '+str(i+1) for i in range(len(opt['bracket_slots']['links']))]
        for row in p['data']:row['value']=str(round(float(row['value'])*rng.uniform(.88,1.1),3))
    elif token in ('types','status','feature1','feature2'):
        common=np.random.default_rng(70)
        pts=[]
        for i,center in enumerate([(-1.3,0),(.3,1.1),(1.1,-.6)]):
            for x,y in common.normal(size=(420,2))*[.5,.43]+center:
                pts.append(dict(x=round(x,4),y=round(y,4),
                    group='Type '+str(i+1) if token=='types' else ('High' if x+y>0 else 'Low'),
                    value=round(abs(x if token=='feature1' else y),4)))
        p['data']=records(pts)
        if token.startswith('feature'):opt.update(limits=[0,3],scale_title='Signal')
    elif token=='tiles':
        # Calibration patterns are visibly synthetic, never study micrographs.
        import base64,io
        from PIL import Image,ImageDraw
        for i in range(1,4):
            for j in range(1,4):
                im=Image.new('RGB',(210,145),'#152534')
                draw=ImageDraw.Draw(im)
                for n in range(1,i+2):
                    x=30+n*33
                    if j in (1,3):draw.ellipse((x-14,54,x+14,82),outline='#65ceae',width=3)
                    if j in (2,3):draw.ellipse((x-7,61,x+7,75),fill='#ed9c6f')
                buf=io.BytesIO()
                im.save(buf,format='PNG')
                k=f'I_{i}_{j}'
                p['assets'][k]=k
                doc['assets'][k]='data:image/png;base64,'+base64.b64encode(buf.getvalue()).decode()

def starter(name='volcano',*,demo=False):
    """Build a fresh layout by key. demo=True fills it with synthetic inputs."""
    if name not in _RECIPES:raise ValueError('Choose a key from starters()')
    title,layout=_RECIPES[name]
    w,h=650,520
    cols=max(map(len,layout))
    doc=project(('Demo · ' if demo else 'Starter · ')+title,w*cols,h*len(layout))
    if demo:doc['notes']='Synthetic examples only. Comparison labels are placeholders.'
    for i,row in enumerate(layout):
        for j,token in enumerate(row):
            idx=len(doc['panels'])
            p=_style(token,[w*j,i*h,w,h],chr(65+idx))
            if demo:_demo(doc,p,token,180+idx)
            else:p=reset_panel(p)
            doc['panels'].append(p)
    return validate(doc)
