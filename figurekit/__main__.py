"""Command-line interface for FigureKit."""
import argparse
import importlib
import json
from . import __version__, catalog, export, load, save, example, template
from .server import serve
from .migrate import migrate

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version=__version__)
    p.add_argument('--plugin',action='append',default=[],help='Import a trusted Python module before loading projects')
    cmds=p.add_subparsers(dest='command')
    ui=cmds.add_parser('studio',help='Open the local composite maker')
    ui.add_argument('--layouts',help='Folder of trusted *.figure.json files to reuse or match at startup')
    ui.add_argument('--port',type=int,default=0)
    ui.add_argument('--no-browser',action='store_true')
    lib=cmds.add_parser('catalog',help='Search helpers and their parameters')
    lib.add_argument('query',nargs='?',default='')
    exp=cmds.add_parser('export',help='Export a saved project')
    exp.add_argument('input')
    exp.add_argument('output')
    exp.add_argument('--width',type=float)
    exp.add_argument('--dpi',type=int,default=440)
    from .starters import starter,starters
    starter_cmd=cmds.add_parser('starter',help='Create a reusable figure layout')
    starter_cmd.add_argument('name',choices=tuple(starters()))
    starter_cmd.add_argument('output')
    starter_cmd.add_argument('--demo',action='store_true',help='Include synthetic example inputs')
    new=cmds.add_parser('example',help='Write a sample project or blank page')
    new.add_argument('name',choices=['paper','gallery','compartments','uptake','outcomes','blank'])
    new.add_argument('output')
    for label in ['template','migrate']:
        c=cmds.add_parser(label)
        c.add_argument('input')
        c.add_argument('output')
    args=p.parse_args()
    for mod in args.plugin:importlib.import_module(mod)
    if not args.command or args.command=='studio':
        serve(getattr(args,'port',0),not getattr(args,'no_browser',False),getattr(args,'layouts',None))
    elif args.command=='catalog':
        info=catalog(args.query)
        for h in info.values():h.pop('example')
        print(json.dumps(info,indent=2,ensure_ascii=False))
    elif args.command=='export':
        doc=load(args.input)
        print('Data sources:',', '.join(sorted({p['source'] for p in doc['panels']})))
        export(doc,args.output,width_inches=args.width,dpi=args.dpi)
    elif args.command=='starter':save(starter(args.name,demo=args.demo),args.output)
    elif args.command=='template':save(template(load(args.input)),args.output)
    elif args.command=='migrate':save(migrate(args.input),args.output)
    elif args.command=='example':save(example(args.name),args.output)

if __name__=='__main__':main()
