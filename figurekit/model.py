"""Portable, inert JSON projects and a single registry for the editor and Python."""
import base64
import copy
import io
import json
import math
from pathlib import Path
import re
from dataclasses import dataclass, asdict
from typing import Callable

import numpy as np
from PIL import Image

VERSION = '1.3.0'
SCHEMA = 1
EXAMPLES = Path(__file__).parent / 'examples'
PROFILES = dict(zip('ABCDEFGHIJKLMNOPQRS', [
    'workflow','volcano','scatter','pathways','volcano','heatmap','workflow',
    'bars','image_grid','bars','bars','receptors','bars','ridges','bars',
    'ridges','bars','ridges','bars']))
PROFILE_OPTIONS = set(('xlim ylim xticks yticks xticklabels yticklabels title_size '
    'font_scale age sex reagent groups route contrast condition cutoff min_abs_fc counts '
    'colors xlabel ylabel fit color line annotation palette limits scale_title rows columns '
    'blocks cells receptors ink error legend comparisons normalize log_x').split())

@dataclass(frozen=True)
class Field:
    """Allowed kinds: text, number, bool, color, choice, json. bounds are inclusive."""
    kind: str
    default: object
    hint: str = ''
    choices: tuple = ()
    low: float | None = None
    high: float | None = None

    def check(self, name, value):
        k = self.kind
        if k in ('color','text','choice') and not isinstance(value,str):
            raise ValueError(f'{name} requires text')
        if k == 'color' and not re.fullmatch(r'#[0-9A-Fa-f]{6}',value):
            raise ValueError(f'{name} requires a hex color like #116674')
        if k == 'bool' and not isinstance(value,bool):
            raise ValueError(f'{name} requires true or false')
        if k == 'choice' and value not in self.choices:
            raise ValueError(f'{name} must be one of {self.choices}')
        if k == 'number':
            if type(value) not in (int,float) or not math.isfinite(value):
                raise ValueError(f'{name} requires a finite number')
            if (self.low is not None and value < self.low) or (self.high is not None and value > self.high):
                raise ValueError(f'{name} is outside the allowed range')

@dataclass
class Helper:
    key: str
    label: str
    category: str
    columns: str
    description: str
    params: dict
    example: list
    draw: Callable
    aliases: tuple
    slots: tuple

REGISTRY = {}

def register(key, label, category, columns='', description='', params=None, example=(),
             aliases=(), slots=()):
    """Register a trusted draw(ctx) function. No code is loaded from project files."""
    def wrap(fn):
        if not re.fullmatch('[a-z][a-z0-9_]*',key) or key in REGISTRY:
            raise ValueError(f'Invalid or duplicate helper: {key}')
        fields={'font_scale':Field('number',1,'Scales panel text',low=.3,high=3)}
        fields.update(params or {})
        if key in ('bars','workflow','nested_sets','volcano','pathways','enrichment','scatter',
                   'distribution','line','image_grid','network_stack','ridges'):
            fields['design']=Field('json',None,'Optional panel geometry, callouts and image slots. See DESIGNS.md.')
        for name,f in fields.items():
            if f.kind not in {'number','text','color','choice','bool','json'}:
                raise ValueError(f'Unknown field kind: {f.kind}')
            f.check(name,f.default)
        REGISTRY[key] = Helper(key,label,category,columns,description,fields,list(example),
                               fn,tuple(aliases),tuple(slots))
        return fn
    return wrap

def catalog(query=''):
    """Return serializable metadata. Search keys, names, categories and aliases."""
    output={}
    for key,h in REGISTRY.items():
        if query.lower() not in ' '.join([key,h.label,h.category,*h.aliases]).lower():
            continue
        item=asdict(h)
        item.pop('draw')
        item['profiles']=[k for k,v in PROFILES.items() if v==key]
        output[key]=item
    return output

def records(data):
    """Normalize pandas or a sequence of dictionaries without modifying the input."""
    if hasattr(data,'columns'):
        if not data.columns.is_unique:
            raise ValueError('Duplicate column names')
        data = data.astype(object).where(data.notna(), '').to_dict('records')
    return [{str(k):('' if v is None else str(v)) for k,v in row.items()} for row in data]

def project(name='Untitled', width=1600, height=1100):
    return dict(schema=SCHEMA,kit_version=VERSION,name=name,width=width,height=height,
                panels=[],assets={},reference=None,notes='')

def panel(kind, box, data=(), *, title='', letter='', params=None, assets=None,
          profile=None, source='user'):
    if kind not in REGISTRY:
        raise ValueError(f'Unknown helper: {kind}')
    return dict(kind=kind,box=list(box),title=title,letter=letter,params=copy.deepcopy(params or {}),
                data=records(data),assets=dict(assets or {}),profile=profile,source=source)

def example(name='gallery'):
    if name not in ('gallery','paper','compartments','uptake','outcomes','blank'):
        raise ValueError('Choose gallery, paper, compartments, uptake, outcomes or blank')
    return project() if name=='blank' else load(EXAMPLES / (name+'.json'))

def validate(doc):
    if doc.get('schema') != SCHEMA:
        raise ValueError('Unsupported project schema')
    if not isinstance(doc.get('name'),str):
        raise ValueError('Expected a project name')
    for key in ('width','height'):
        if type(doc.get(key)) is not int or not 120<=doc[key]<=6000:
            raise ValueError(f'{key} must be an integer from 120 to 6000')
    if not isinstance(doc['panels'],list) or len(doc['panels'])>80:
        raise ValueError('Expected a list of at most 80 panels')
    if not isinstance(doc['assets'],dict):
        raise ValueError('Expected an assets dictionary')
    for s in [doc.get('reference'), *doc['assets'].values()]:
        if s is not None and (not isinstance(s,str) or not re.match(r'^data:image/(png|jpeg|webp);base64,',s)):
            raise ValueError('Use embedded PNG, JPEG or WebP images')
    for i,p in enumerate(doc['panels'],1):
        if not isinstance(p.get('title'),str) or not isinstance(p.get('letter'),str):
            raise ValueError(f'Panel {i} needs a title and letter, possibly empty')
        if not isinstance(p.get('params'),dict):
            raise ValueError(f'Panel {i} needs a parameter dictionary')
        k=p['kind']
        if k not in REGISTRY:
            raise ValueError(f'Panel {i}: missing helper {k}. Load its trusted plugin first.')
        box=p['box']
        if len(box)!=4 or any(type(x) not in (float,int) or not math.isfinite(x) for x in box):
            raise ValueError(f'Panel {i} needs four finite coordinates')
        x,y,w,h=box
        if min(x,y)<0 or min(w,h)<20 or x+w>doc['width']+.001 or y+h>doc['height']+.001:
            raise ValueError(f'Panel {i} lies outside the page or is smaller than 20 design units')
        profile=p.get('profile')
        if profile and PROFILES.get(profile)!=k:
            raise ValueError(f'Profile {profile} does not implement {k}')
        allowed=PROFILE_OPTIONS if profile else set(REGISTRY[k].params)
        extra=set(p['params'])-allowed
        if extra:
            raise ValueError(f'Panel {i}: unknown options {sorted(extra)}')
        design=p['params'].get('design')
        if design is not None:
            if not isinstance(design,dict) or not isinstance(design.get('size'),list) or len(design['size'])!=2:
                raise ValueError('Design requires size [width, height]')
            if any(type(n) not in (int,float) or not math.isfinite(n) or n<=0 for n in design['size']):
                raise ValueError('Frame dimensions must be finite and positive')
            if design.get('diagram') and k not in ('image_grid','workflow'):
                raise ValueError('Only image_grid and workflow support freeform diagrams')
        if not profile:
            for name,val in p['params'].items():
                REGISTRY[k].params[name].check(name,val)
        if not isinstance(p['data'],list) or not all(isinstance(r,dict) for r in p['data']):
            raise ValueError(f'Panel {i} needs a list of rows')
        if p.get('source') not in ('user','reference','synthetic','draft'):
            raise ValueError(f'Panel {i} needs a source tag')
        if not isinstance(p.get('assets'),dict):
            raise ValueError('Panel asset bindings must be a dictionary')
        if p['params'].get('source_gap') is not None and p['source']!='reference':
            raise ValueError('source_gap is a reference-only axis break. Reset the panel.')
        if k=='bars' and p.get('digest') and p['source']!='reference':
            raise ValueError('Reset the reference bar panel before replacing values or comparisons.')
        cloud=p['params'].get('source_cloud')
        if cloud is not None and (p.get('source')!='reference' or p['data'] or k!='scatter'
                                 or p['params'].get('view') not in ('embedding','quadrants')):
            raise ValueError('Source clouds are reference-only. Reset the panel before supplying new rows.')
        if p.get('source')=='reference' and p.get('digest')!=digest(p['data']):
            raise ValueError('Reference rows changed. Reset this panel before adding new data.')
    return doc

def digest(data):
    import hashlib
    return hashlib.sha256(json.dumps(data,sort_keys=True,ensure_ascii=True).encode()).hexdigest()

def load(path):
    return validate(json.loads(Path(path).read_text(encoding='utf-8')))

def save(doc,path):
    s=json.dumps(validate(doc),ensure_ascii=False,allow_nan=False)
    Path(path).write_text(s,encoding='utf-8')

def decode_image(uri):
    raw=base64.b64decode(uri.split(',',1)[1],validate=True)
    with Image.open(io.BytesIO(raw)) as im:
        if im.format not in ('PNG','JPEG','WEBP') or im.width*im.height>24000000:
            raise ValueError('Use PNG, JPEG or WebP up to 24 megapixels')
        if im.mode not in ('L','LA','P','1','RGB','RGBA'):
            raise ValueError('Supply a display-ready 8-bit image')
        return np.asarray(im.convert('RGBA'))

def embed(path):
    path=Path(path)
    ext=path.suffix.lower()[1:]
    if ext=='jpg':ext='jpeg'
    if ext not in ('jpeg','webp','png'):
        raise ValueError('Use a PNG, JPEG or WebP')
    uri='data:image/'+ext+';base64,'+base64.b64encode(path.read_bytes()).decode('ascii')
    decode_image(uri)
    return uri
