"""Single-user loopback editor. No project files are read or written by HTTP."""
import csv
import io
import json
import webbrowser
from pathlib import Path
from http.server import HTTPServer, BaseHTTPRequestHandler
from . import demo_rows, load, catalog, example, render, validate, template, reset_panel, regions, match_layout

UI=Path(__file__).parent/'ui'
FORMATS=dict(png='image/png',svg='image/svg+xml',pdf='application/pdf')
STATIC={'/':('index.html','text/html'),'/app.js':('app.js','text/javascript'),
        '/style.css':('style.css','text/css')}

def parse_table(text):
    s=text.lstrip('\ufeff').strip('\r\n')
    lines=s.splitlines()
    if not lines:raise ValueError('Paste or load a table with a header')
    rows=csv.reader(io.StringIO(s),delimiter='\t' if '\t' in lines[0] else ',',strict=True)
    head=[v.strip() for v in next(rows)]
    if not head or '' in head or len(set(head))!=len(head):
        raise ValueError('Column names must be unique and nonempty')
    result=[]
    for row in rows:
        if not row:continue
        if len(row)!=len(head):raise ValueError(f'Line {rows.line_num} has the wrong number of fields')
        result.append(dict(zip(head,row)))
    if not result:raise ValueError('No data rows')
    return result

class Handler(BaseHTTPRequestHandler):
    def respond(self,value,mime='application/json',status=200):
        data=value if isinstance(value,bytes) else json.dumps(value,allow_nan=False).encode()
        self.send_response(status)
        self.send_header('Content-Type',mime)
        self.send_header('Content-Length',str(len(data)))
        self.send_header('Cache-Control','no-store')
        self.send_header('X-Content-Type-Options','nosniff')
        self.send_header('Content-Security-Policy',"default-src 'self'; img-src 'self' data: blob:; style-src 'self' 'unsafe-inline'; frame-ancestors 'none'; object-src 'none'")
        self.end_headers()
        try:self.wfile.write(data)
        except (BrokenPipeError, ConnectionResetError):pass

    def local(self):
        allowed={f'{host}:{self.server.server_port}' for host in ('127.0.0.1','localhost')}
        host=self.headers.get('Host','')
        if host not in allowed or self.headers.get('Origin','http://'+host)!='http://'+host:
            self.respond('Local requests only',status=403)
            return False
        return True

    def do_GET(self):
        if not self.local():return
        if self.path in STATIC:
            name,mime=STATIC[self.path]
            return self.respond((UI/name).read_bytes(),mime)
        if self.path=='/layouts':
            return self.respond([d['name'] for d in self.server.layouts])
        if self.path=='/catalog':return self.respond(catalog())
        if self.path in ('/paper','/gallery','/compartments','/uptake','/outcomes','/blank'):
            return self.respond(example(self.path[1:]))
        self.respond('Unknown endpoint',status=404)

    def do_POST(self):
        if not self.local():return
        try:
            n=int(self.headers['Content-Length'])
            if self.headers.get('Content-Type')!='application/json' or not 0<n<70000000:
                raise ValueError('Use a JSON project smaller than 70 MB')
            body=json.loads(self.rfile.read(n))
            if self.path=='/table':return self.respond(parse_table(body))
            if self.path=='/demo-rows':return self.respond(demo_rows(body))
            if self.path=='/reset':return self.respond(reset_panel(body))
            if self.path=='/validate':validate(body);return self.respond(True)
            if self.path=='/template':return self.respond(template(body))
            if self.path=='/layout':
                return self.respond(template(self.server.layouts[int(body)]))
            if self.path=='/regions':
                validate(body)
                matched=match_layout(body,self.server.layouts) if self.server.layouts else None
                return self.respond(matched or match_layout(body) or dict(boxes=regions(body)))
            if self.path=='/render':
                doc=body['project']
                fmt=body['format']
                preview=bool(body.get('preview',False))
                dpi=body.get('dpi',440)
                if preview:dpi=min(420,max(20,int(1900*220/max(doc['width'],doc['height']))))
                return self.respond(render(doc,fmt,preview=preview,dpi=dpi,width_inches=body.get('inches')),FORMATS[fmt])
            self.respond('Unknown endpoint',status=404)
        except Exception as exc:
            self.respond(str(exc),status=400)

def serve(port=0,open_browser=True,layouts_dir=None):
    # Only read projects from an explicitly supplied folder at startup.
    layouts=[]
    if not layouts_dir:
        from .starters import starter, starters
        layouts=[starter(name) for name in starters()]
        layouts += [template(example(k)) for k in ['paper','compartments','uptake','outcomes']]
    if layouts_dir:
        path=Path(layouts_dir)
        if not path.is_dir():raise ValueError('No such layouts directory')
        for f in sorted(path.glob('*.figure.json')):
            d=load(f)
            clean=template(d)
            clean.update(name=d['name'],reference=d.get('reference'))
            layouts.append(clean)
    with HTTPServer(('127.0.0.1',port),Handler) as server:
        server.layouts=layouts
        url=f'http://127.0.0.1:{server.server_port}/'
        print(f'FigureKit is open at {url}  (Ctrl+C to stop)',flush=True)
        if open_browser:webbrowser.open(url)
        try:server.serve_forever()
        except KeyboardInterrupt:pass
