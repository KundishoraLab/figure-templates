"""Import trusted projects from the original Figure_template package."""
import csv
from pathlib import Path
from . import _paper
from .model import project, panel, embed, digest, PROFILES, validate

def migrate(directory,source='reference'):
    directory=Path(directory)
    cfg=_paper.read_config(directory)
    doc=project(directory.name,1629,2047)
    if (directory/'original.webp').is_file():
        doc['reference']=embed(directory/'original.webp')
    for letter,raw in cfg.items():
        opts=dict(raw)
        names=opts.pop('assets',{})
        title=opts.pop('title','')
        label=opts.pop('letter',letter)
        path=directory/'data'/opts.pop('file',letter+'.csv')
        rows=[]
        if path.exists():
            with path.open(encoding='utf-8-sig',newline='') as file:
                rows=list(csv.DictReader(file))
        needed={'A':['mouse','tube','syringe'],'G':['mouse','protein','syringe'],
                'L':['bbb','astrocyte','receptor1','receptor2'],'J':['coronal'],'K':['brain']}.get(letter,[])
        if letter=='I':
            needed=[f'I_{i+1}_{j+1}' for i in range(len(opts['rows'])) for j in range(len(opts['columns']))]
        assets={}
        for slot in needed:
            name=names.get(slot,slot+'.png')
            path=directory/'assets'/name
            if path.exists():
                doc['assets'][name]=embed(path)
                assets[slot]=name
        l,t,r,b=_paper.LAYOUT[letter][:4]
        p=panel(PROFILES[letter],[l,t,r-l,b-t],rows,title=title,letter=label,params=opts,
                assets=assets,profile=letter,source=source)
        if source=='reference':p['digest']=digest(p['data'])
        doc['panels'].append(p)
    return validate(doc)
