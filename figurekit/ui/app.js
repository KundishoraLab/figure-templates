"use strict";
const $=id=>document.getElementById(id), clone=value=>JSON.parse(JSON.stringify(value));
let doc,lib,selected=-1,tab='Style',drawing='',past=[],future=[],dirty=false;
let rev=0,timer,pending=false,previewURL,stroke;
const current=()=>doc.panels[selected];
function el(tag,parent,txt,cls){
  const e=document.createElement(tag);
  if(txt!==undefined)e.textContent=txt;
  if(cls)e.className=cls;
  parent.append(e);return e;
}
function status(msg,bad=false){$('status').textContent=msg;$('status').classList.toggle('bad',bad)}
function guard(fn){return async (...args)=>{try{await fn(...args)}catch(e){status(e.message,true);alert(e.message)}}}
async function request(url,data,binary=false){
  const r=await fetch('/'+url,data===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(data)});
  if(!r.ok)throw Error(await r.json());
  return binary?r.blob():r.json();
}
function button(parent,txt,fn,cls){const e=el('button',parent,txt,cls);e.onclick=guard(fn);return e}
function opt(sel,name,val){const e=el('option',sel,name);e.value=val}
function pick(accept,callback){
  const e=document.createElement('input');e.type='file';e.accept=accept;
  e.onchange=guard(()=>callback(e.files[0]));e.click();
}
function download(blob,name){
  const a=document.createElement('a');a.href=URL.createObjectURL(blob);
  a.download=name.replace(/[^\w. -]/g,'_');a.click();setTimeout(()=>URL.revokeObjectURL(a.href),15000);
}
function jsonDownload(data){download(new Blob([JSON.stringify(data)],{type:'application/json'}),data.name+'.figure.json')}
function imageFile(f){
  if(!['image/png','image/jpeg','image/webp'].includes(f.type)||f.size>22000000)
    throw Error('Choose a PNG, JPEG or WebP file up to 22 MB');
  return new Promise((resolve,reject)=>{
    const reader=new FileReader();
    reader.onload=()=>{const im=new Image();
      im.onload=()=>im.width*im.height>24000000?reject(Error('Maximum 24 megapixels')):resolve(im);
      im.onerror=()=>reject(Error('Invalid image'));im.src=reader.result};
    reader.onerror=()=>reject(Error('Cannot read file'));reader.readAsDataURL(f);
  });
}
function prune(){
  const used=new Set(doc.panels.flatMap(p=>Object.values(p.assets)));
  for(const k of Object.keys(doc.assets))if(!used.has(k))delete doc.assets[k];
}
function snapshot(){
  return {doc:clone(doc),selected,tab,opacity:$('opacity').value};
}
function mark(){
  past.push(snapshot());if(past.length>20)past.shift();future=[];dirty=true;
}
function canLeave(){
  if(pending&&!confirm('Discard unapplied table or option edits?'))return false;
  pending=false;return true;
}
function historyStep(back){
  const a=back?past:future,b=back?future:past;
  if(!a.length||!canLeave())return;
  b.push(snapshot());const s=a.pop();
  doc=s.doc;selected=s.selected;tab=s.tab;$('opacity').value=s.opacity;
  drawing='';dirty=true;update();
}
function setProject(data,clean=true){
  if(doc&&!canLeave())return;
  if(dirty&&!confirm('Replace the unsaved page? Undo can restore recent pages in this tab.'))return;
  if(doc)mark();
  doc=data;selected=doc.panels.length?0:-1;tab='Style';drawing='';dirty=!clean;
  $('zoom').value='fit';$('opacity').value=doc.reference&&doc.panels.every(p=>p.source==='draft')?85:0;
  update();
}
function refresh(){
  const serial=++rev;
  clearTimeout(timer);status('Rendering…');
  $('undo').disabled=!past.length;$('redo').disabled=!future.length;
  $('info').textContent=doc.width+' × '+doc.height+'   ·   '+doc.panels.length+' panels'+(dirty?'   ·   Unsaved':'');
  timer=setTimeout(async()=>{
    try{
      const blob=await request('render',{project:{...doc,reference:null},preview:true,format:'png'},true);
      if(serial!==rev)return;
      if(previewURL)URL.revokeObjectURL(previewURL);
      previewURL=URL.createObjectURL(blob);$('preview').src=previewURL;
      status('Preview ready');
    }catch(e){if(serial===rev){$('preview').removeAttribute('src');status(e.message,true)}}
  },140);
}
function fit(){
  if(!doc)return;
  let z=+$('zoom').value;
  if(!z)z=Math.min(($('stage').clientWidth-48)/doc.width,($('stage').clientHeight-48)/doc.height);
  Object.assign($('page').style,{width:doc.width*z+'px',height:doc.height*z+'px'});
}
function update(){
  prune();
  for(const key of ['name','width','height','notes'])$(key).value=doc[key]||'';
  $('traceTools').hidden=!doc.reference; $('match').textContent='';
  if(doc.reference)$('overlay').src=doc.reference;else $('overlay').removeAttribute('src');
  $('overlay').style.opacity=$('opacity').value/100;
  fit();boxes();inspect();refresh();
}
function position(e,b){
  const [x,y,w,h]=b;
  Object.assign(e.style,{left:100*x/doc.width+'%',top:100*y/doc.height+'%',
    width:100*w/doc.width+'%',height:100*h/doc.height+'%'});
}
function boxes(){
  const layer=$('boxes');layer.textContent='';
  layer.classList.toggle('draw',!!drawing);
  $('draw').classList.toggle('active',!!drawing);
  $('draw').textContent=drawing?'Cancel draw':'Draw panel';
  doc.panels.forEach((p,i)=>{
    const e=el('div',layer,undefined,'box'+(selected===i?' selected':'')+(p.source==='draft'?' draft':''));
    e.dataset.index=i;position(e,p.box);
    if(p.source==='draft')el('span',e,(p.letter||i+1)+' · Draft','tag');
    if(i===selected&&!drawing){
      for(const [idx,x,y] of [['nw',0,0],['ne',100,0],['se',100,100],['sw',0,100]]){
        const h=el('span',e,undefined,'handle');h.dataset.corner=idx;
        Object.assign(h.style,{left:x+'%',top:y+'%',cursor:idx+'-resize'});
      }
    }
  });
}
function letter(){
  let n=0,txt;
  do {txt=(n>=26?String.fromCharCode(64+Math.floor(n/26)):'')+String.fromCharCode(65+n%26);n++}
  while(doc.panels.some(p=>p.letter===txt));return txt;
}
function blank(kind,box){
  return {kind,box,letter:letter(),title:'',source:'draft',profile:null,params:{},assets:{},data:[]};
}
function add(kind,box=null){
  if(!canLeave())return;
  if(doc.panels.length>=80)throw Error('Page limit of 80 panels');
  mark();
  if(!box){
    const w=Math.floor((doc.width-24)/3),h=Math.round(w*.74);
    const bottoms=[12,...doc.panels.map(p=>p.box[1]+p.box[3]+6)].sort((a,b)=>a-b);
    outer:for(const y of bottoms)for(let i=0;i<3;i++){
      const x=12+i*w;
      if(!doc.panels.some(p=>{const [a,b,c,d]=p.box;return x<a+c&&x+w-4>a&&y<b+d&&y+h>b})){
        if(y+h+12>6000||doc.reference&&y+h>doc.height)break outer;
        box=[x,y,w-4,h];doc.height=Math.max(doc.height,Math.ceil(y+h+6));break outer;
      }
    }
    if(!box)throw Error('No empty slot. Use Draw panel to choose a position.');
  }
  const p=blank(kind,box);
  if(doc.reference)p.reference_box=box.slice();
  doc.panels.push(p);selected=doc.panels.length-1;drawing='';tab='Data';update();
}
const paths={
volcano:'M3 4l4 6m1 3 3 6m3-3 2-5m2-4 2-4',scatter:'M3 18l18-13M6 11h1m5 5h1m5-13h1',
heatmap:'M3 4h18v16H3zM9 4v16m6 0V4M3 12h18',
bars:'M4 20V10h5v10m4 0V5h5v15M3 20h18',
forest:'M13 2v20M5 6h11M9 4v4m1 4h10m-4-2v4m-13 4h10m-5-2v4',
line:'M3 18l6-11 5 6 7-9M3 21h18',
distribution:'M6 7h12v10H6zM9 3h6m-3 0v4M6 13h12m-6 4v4m-3 0h6',
pathways:'M4 5h16v2H4zM4 11h12v2H4zM4 17h8v2H4z',
ridges:'M3 11q5 0 6-6t5 2 7 4M3 19q7 0 9-5t5 2 4 3',
nested_sets:'M3 12a9 9 0 1 0 18 0 9 9 0 1 0-18 0M11 12a5 5 0 1 0 10 0 5 5 0 1 0-10 0',
network_stack:'M3 6l8 5 7-5m-15 12 8-7 7 7M21 4v4m0 8v4',
enrichment:'M3 3v18h18M7 15h1m3-3h1m3-6h2m-1-1v2',
image_grid:'M4 4h16v16H4zM4 12h16M12 4v16',
text:'M4 5h16M12 5v15M8 20h8',workflow:'M3 12h7M10 5v14m0 0h10M10 5h10M10 12h10',
image:'M4 4h16v16H4zM4 17l5-6 3 3 3-5 5 8'};
function library(){
  const l=$('library');l.textContent='';
  const query=$('search').value.toLowerCase();
  for(const [key,h] of Object.entries(lib)){
    if(![key,h.label,h.category,...h.aliases].join(' ').toLowerCase().includes(query))continue;
    const btn=button(l,'',()=>{
      if(drawing){drawing=key;status('Draw a '+h.label+' region');return}
      if(doc.reference&&+$('opacity').value>0){drawing=key;boxes();status('Draw a '+h.label+' region');return}
      add(key);
    });
    btn.title=h.description;
    const ico=document.createElementNS('http://www.w3.org/2000/svg','svg');
    ico.setAttribute('viewBox','0 0 24 24');ico.setAttribute('width',29);ico.setAttribute('height',29);
    ico.setAttribute('class','icon');
    const path=document.createElementNS(ico.namespaceURI,'path');path.setAttribute('d',paths[key]||paths.workflow);
    path.setAttribute('stroke','currentColor');path.setAttribute('stroke-width','1.6');path.setAttribute('fill','none');
    ico.append(path);btn.append(ico,h.label);
  }
}
const clamp=(v,a,b)=>Math.min(b,Math.max(a,v));
function point(event){
  const b=$('page').getBoundingClientRect();
  return [clamp(Math.round((event.clientX-b.x)*doc.width/b.width),0,doc.width),
          clamp(Math.round((event.clientY-b.y)*doc.height/b.height),0,doc.height)];
}
$('boxes').onpointerdown=e=>{
  if(!canLeave()||e.button!==0)return;
  const hit=e.target.closest('.box'),corner=e.target.dataset.corner;
  const [x,y]=point(e);
  if(drawing){
    const node=el('div',$('boxes'),undefined,'box selected draft');
    stroke={x,y,node,draw:true};position(node,[x,y,0,0]);
  }else{
    selected=hit?Number(hit.dataset.index):-1;
    boxes();inspect();if(selected<0)return;
    stroke={x,y,corner,base:current().box.slice(),node:$('boxes').children[selected]};
  }
  $('boxes').setPointerCapture(e.pointerId);
};
$('boxes').onpointermove=e=>{
  if(!stroke)return;
  const [a,b]=point(e),{x,y,node,corner,base}=stroke,dx=a-x,dy=b-y;
  let r;
  if(stroke.draw)r=[Math.min(a,x),Math.min(b,y),Math.abs(dx),Math.abs(dy)];
  else{
    let [l,t,w,h]=base,right=l+w,bottom=t+h;
    if(!corner)r=[clamp(l+dx,0,doc.width-w),clamp(t+dy,0,doc.height-h),w,h];
    else{
      if(corner.includes('w'))l=clamp(l+dx,0,right-20);else right=clamp(right+dx,l+20,doc.width);
      if(corner.includes('n'))t=clamp(t+dy,0,bottom-20);else bottom=clamp(bottom+dy,t+20,doc.height);
      r=[l,t,right-l,bottom-t];
    }
  }
  stroke.result=r;position(node,r);
};
$('boxes').onpointerup=guard(()=>{
  if(!stroke)return;const {result,draw}=stroke;stroke=null;
  if(!result||Math.min(...result.slice(2))<20){boxes();return}
  if(draw)add(drawing,result);
  else{mark();current().box=result;update()}
});
$('boxes').onpointercancel=()=>{stroke=null;boxes()};
function field(parent,key,spec,val,change){
  const kind=spec.kind,compact=['bool','number','color'].includes(kind);
  const wrap=el('div',parent,undefined,'field'+(compact?' compact':''));
  const display=({xlabel:'X label',ylabel:'Y label',xlim:'X range',ylim:'Y range',min_abs_fc:'Minimum |log₂ FC|'})[key]||key.split('_').join(' ');
  el('span',wrap,display.charAt(0).toUpperCase()+display.slice(1));
  const tag=kind==='choice'?'select':kind==='json'||(['title','body'].includes(key)||key.startsWith('callout'))?'textarea':'input';
  const input=el(tag,wrap);
  input.setAttribute('aria-label',key);
  if(tag==='input')input.type={bool:'checkbox',number:'number',color:'color'}[kind]||'text';
  if(kind==='number'){input.step='any';if(spec.low!=null)input.min=spec.low;if(spec.high!=null)input.max=spec.high}
  if(kind==='choice')for(const choice of spec.choices)opt(input,choice,choice);
  if(kind==='json'){input.className='code';input.rows=2}
  if(kind==='bool')input.checked=val;
  else input.value=kind==='json'?JSON.stringify(val):val;
  if(kind==='json'&&spec.hint)el('small',wrap,spec.hint);
  wrap.title=spec.hint||'';
  input.onchange=guard(()=>{
    if(kind==='json'){
      try{JSON.parse(input.value)}catch(e){input.value=JSON.stringify(val);throw Error('Use valid JSON for '+key)}
    }
    const v=kind==='bool'?input.checked:kind==='json'?JSON.parse(input.value):kind==='number'?Number(input.value):input.value;
    if(kind==='number'&&(!input.value||!input.validity.valid)){input.value=val;throw Error('Value outside permitted range')}
    mark();change(v);val=v;refresh();
  });
}
function tableText(data,cols){
  if(!data.length)return cols+'\n';
  const head=[...new Set(data.flatMap(Object.keys))];
  function quote(v){v=String(v??'');return /[,\r\n"]/.test(v)?'"'+v.split('"').join('""')+'"':v}
  return [head.map(quote).join(','),...data.map(r=>head.map(k=>quote(r[k])).join(','))].join('\n');
}
function showOption(p,k){
  const o=p.params,v=o.view||'xy';
  if(k==='source_gap'||k==='source_cloud')return false;
  if(o.source_cloud)return ['font_scale','legend'].includes(k)||(k==='scale_title'&&o.encoding==='continuous');
  if(p.kind==='bars'){
    if(k==='paired'&&p.source==='reference')return false;
    if(['point_fills','point_edges','single_width','condition_rows','bar_style'].includes(k)&&o.paired&&o.orientation!=='horizontal')return false;
    if(k==='slot_labels'&&!o.bracket_slots)return false;
    if(!o.paired&&['pair_width','pair_spacing','pair_ticks','legend','first_fill','pair_base','control_ink','second_fill'].includes(k))return false;
  }
  if(p.kind==='scatter'){
    if(k==='view'&&p.source==='reference')return false;
    if(['color','fit','pearson','grouped','log_x','density','bandwidth'].includes(k))return v==='xy';
    if(['xlabel','ylabel'].includes(k))return v!=='embedding';
    if(['gates','facet_ylabels','facet_notes'].includes(k))return v==='quadrants';
    if(['equal_aspect','encoding'].includes(k))return v==='embedding';
    const feat=v==='embedding'&&o.encoding==='continuous';
    if(['limits','gradient','scale_title'].includes(k))return feat;
    if(k==='raster_points')return v!=='xy';
    if(k==='category_order')return v!=='xy'&&!feat;
    if(k==='palette')return !feat;
  }
  return true;
}
function inputSchema(p,h){
  const o=p.params;
  if(o.source_cloud)return ['', 'Reference image only. No event or cell coordinates are available. Reset this panel to plot your own rows.'];
  if(p.kind==='volcano'&&!p.profile)return ['log2fc,p,name,label,label_x,label_y','Use p or neglog10p. Supply name for automatic top labels. Optional label overrides the name. label_x and label_y pin the label in data units. Set cutoff and min_abs_fc in Style.'];
  if(o.paired)return ['group,series,value','One row per replicate. Put the common control first. Use exactly two series per group. Add your own test labels in Style.'];
  if(o.view==='quadrants')return ['facet,group,x,y','Use display coordinates. Gates and notes are optional and keyed by facet.'];
  if(o.view==='embedding')return ['x,y,'+(o.encoding==='continuous'?'value':'group'),'One row per cell. Use precomputed coordinates and a category or numeric feature.'];
  return [h.columns,h.description];
}
function inspect(){
  const root=$('inspector');root.textContent='';
  const intro=el('section',root);el('label',intro,'PANEL INSPECTOR');
  const sel=el('select',intro);sel.setAttribute('aria-label','Selected panel');
  opt(sel,'Select a panel',-1);
  doc.panels.forEach((p,i)=>opt(sel,(p.letter||i+1)+'  ·  '+(p.title||lib[p.kind].label),i));
  sel.value=selected;
  sel.onchange=()=>{if(!canLeave()){sel.value=selected;return}selected=+sel.value;boxes();inspect()};
  const p=current();
  if(!p){
    el('h2',intro,'Build a composite');
    el('p',intro,'Choose a graph on the left or paste a figure to trace. Drag panels to move them and use the corners to resize.');
    return;
  }
  const h=lib[p.kind];
  const heading=el('h2',intro,h.label);
  el('span',heading,{reference:'Reference',synthetic:'Demo',user:'Your inputs',draft:'Draft'}[p.source],
     'pill'+(p.source==='user'?'':' warn'));
  if(p.source==='draft'){
    const choose=el('select',intro);choose.setAttribute('aria-label','Panel type');
    for(const item of Object.values(lib))opt(choose,item.label,item.key);
    choose.value=p.kind;
    choose.onchange=()=>{
      if(!canLeave())return;
      mark();Object.assign(p,{kind:choose.value,profile:null,params:{},assets:{},data:[]});
      tab='Data';update();
    };
  }
  const bar=el('div',root,undefined,'tabs');
  for(const name of ['Style','Data','Layout'])button(bar,name,()=>{if(canLeave()){tab=name;inspect()}},tab===name?'active':'');
  const sect=el('section',root);
  if(tab==='Style'){
    for(const k of ['letter','title'])field(sect,k,{kind:'text'},p[k],v=>{
      p[k]=v;sel.selectedOptions[0].textContent=(p.letter||selected+1)+' · '+(p.title||h.label);boxes()
    });
    if(h.profiles.length){
      const choose=el('select',sect);choose.setAttribute('aria-label','Style profile');
      opt(choose,'Standard style','');
      for(const key of h.profiles)opt(choose,'Study profile '+key,key);
      choose.value=p.profile||'';
      choose.disabled=p.source==='reference';
      choose.onchange=guard(async()=>{
        if(!canLeave())return;
        const profile=choose.value||null;
        const redraft=await request('reset',{...p,profile,params:{}});
        mark();p.profile=profile;p.params=redraft.params;
        if(!h.columns)p.source='draft';
        update();
      });
    }
    if(!p.profile){
      if(p.kind==='volcano'&&p.source!=='reference'){
        button(sect,'Use top annotations',()=>{
          mark();Object.assign(p.params,{count_layout:'header',counts:true,count_arrows:true,ring_labels:true,
             top_labels:3,tint_boxes:true,label_layout:'rails',label_scale:.84});update();
        },'wide');
      }
      const design=p.params.design;
      const modes=['paired','view','encoding','orientation','count_layout'];
      const order=k=>modes.includes(k)?modes.indexOf(k):6;
      for(const [key,f] of Object.entries(h.params).sort(([a],[b])=>order(a)-order(b))){
        if(!showOption(p,key))continue;
        if(key==='design'||(design?.diagram&&key!=='font_scale')||
           (key==='source_boxes'&&p.source!=='reference'))continue;
        field(sect,key,f,key in p.params?p.params[key]:f.default,v=>{p.params[key]=v;if(modes.includes(key))inspect()});
      }
      if(h.params.design){
        const d=el('details',sect);
        el('summary',d,'Panel geometry & callouts');
        if(design)for(const [i,it] of (design.items||[]).entries()){
          if(it.type!=='text')continue;
          field(d,'callout '+(i+1),{kind:'text'},it.text,v=>{
            it.text=v;
            d.querySelector('[aria-label="design"]').value=JSON.stringify(design);
          });
        }
        field(d,'design',h.params.design,design||null,v=>{p.params.design=v;inspect()});
      }
    }else{
      el('p',sect,'Edit the original style options as JSON. Reference annotations are transcribed.');
      const optbox=el('textarea',sect,undefined,'code');optbox.rows=15;
      optbox.value=JSON.stringify(p.params,null,2);optbox.oninput=()=>pending=true;
      button(sect,'Apply options',async()=>{
        const opts=JSON.parse(optbox.value);
        const trial=clone(doc);trial.panels[selected].params=opts;await request('validate',trial);
        mark();p.params=opts;pending=false;update();
      },'wide');
    }
    if(p.source==='draft')button(sect,'Go to data →',()=>{if(canLeave()){tab='Data';inspect()}},'wide');
  }else if(tab==='Data'){
    const [columns,description]=inputSchema(p,h);
    el('p',sect,description);
    if(p.source==='reference'){
      el('p',sect,'Reference inputs may contain estimated values or cropped images. Reset to clear study labels, tests, limits and images before using new inputs.');
      button(sect,'Reset for my inputs',()=>reset(p),'solid wide');
    }
    if(columns){
      const t=el('textarea',sect,undefined,'code');t.rows=11;t.id='table';
      t.value=tableText(p.data,columns);
      t.readOnly=p.source==='reference';t.oninput=()=>pending=true;
      if(!t.readOnly){
        el('p',sect,'Paste CSV or tab-separated rows with headers. Replace all demo rows before using your own inputs.');
        if(p.kind==='bars'&&p.source!=='draft')el('p',sect,'Applying new rows clears comparison labels and condition rows. Saved bracket positions remain available.');
        async function apply(txt){
          const data=await request('table',txt);
          if(p.source==='synthetic'&&!confirm('Have you replaced all synthetic values with your own data? Cancel keeps the existing demo.'))return;
          const params=clone(p.params);
          if(p.kind==='bars'&&p.source!=='draft')
            for(const key of ['brackets','comparisons','slot_labels','condition_rows'])delete params[key];
          const trial={...doc,reference:null,panels:[{...p,params,data,source:'user'}]};
          await request('render',{project:trial,format:'png',preview:true},true);
          if(p!==current())return;
          mark();p.params=params;p.data=data;p.source='user';pending=false;update();
        }
        const r=el('div',sect,undefined,'row');
        button(r,'Load CSV / TSV',()=>pick('.csv,.tsv,.txt',async f=>apply(await f.text())));
        button(r,'Apply data',()=>apply(t.value),'solid');
        if(p.source==='draft'&&h.example.length)
          button(sect,'Try synthetic data',async()=>{
            if(!canLeave())return;
            const rows=await request('demo-rows',p);
            if(p!==current())return;
            mark();p.source='synthetic';p.data=rows;update();
          },'wide');
      }
    }
    if(p.source!=='reference'){
      let slots=h.slots;
      if(p.profile==='G')slots=['mouse','protein','syringe'];
      if(p.profile==='J')slots=['coronal'];
      if(p.profile==='K')slots=['brain'];
      if(p.kind==='image_grid'&&!p.params.design?.diagram){
        const rows=p.params.rows||h.params.rows.default,cols=p.params.columns||h.params.columns.default;
        slots=Array.isArray(rows)&&Array.isArray(cols)&&rows.length*cols.length<=100?
           rows.flatMap((_,i)=>cols.map((__,j)=>'I_'+(i+1)+'_'+(j+1))):[];
        el('p',sect,'Set row and column names in Style before assigning tiles.');
      }
      if(p.params.design){
        const items=p.params.design.items||[];
        const names=items.filter(it=>it.type==='image').map(it=>it.slot);
        slots=[...new Set([...(p.params.design.diagram?[]:slots),...names])];
        if(names.length&&h.columns)el('p',sect,'Optional artwork. You can activate the chart with data alone.');
      }
      for(const slot of slots){
        const btn=button(sect,(p.assets[slot]?'✓ Replace ':'+ Assign ')+slot,()=>pick('image/png,image/jpeg,image/webp',async f=>{
          const img=await imageFile(f);mark();
          const id=crypto.getRandomValues(new Uint32Array(4)).join('-')+'.'+slot;doc.assets[id]=img.src;p.assets[slot]=id;update();
        }),'wide');btn.style.marginTop='7px';
      }
      if(p.kind==='image'&&doc.reference&&p.source==='draft'){
        button(sect,'Use reference crop',()=>{
          if(!confirm('Export these pixels as a reference image? Labels inside it will be fixed. Check image reuse permissions before publication.'))return;
          const img=$('overlay'),[x,y,w,h]=p.box;
          const a=img.naturalWidth/doc.width,b=img.naturalHeight/doc.height;
          const canvas=document.createElement('canvas');
          canvas.width=Math.round((x+w)*a)-Math.round(x*a);
          canvas.height=Math.round((y+h)*b)-Math.round(y*b);
          canvas.getContext('2d').drawImage(img,-Math.round(x*a),-Math.round(y*b));
          const content=canvas.toDataURL('image/png');
          const id='crop-'+crypto.getRandomValues(new Uint32Array(4)).join('-');
          mark();p.title='';p.letter='';p.source='reference';
          p.digest='4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945';
          doc.assets[id]=content;p.assets.image=id;p.reference_box=p.box.slice();update();
        },'wide');
      }
      if(!h.columns&&p.source==='draft'){
        el('p',sect,'Set labels or text in Style, then activate.');
        button(sect,'Activate panel',()=>{mark();p.source='user';update()},'wide solid');
      }
    }
  }else{
    el('p',sect,'Design units from the top left. You can also drag the panel or its corner handles.');
    ['x','y','width','height'].forEach((k,i)=>field(sect,k,{kind:'number'},p.box[i],val=>{
      const b=p.box.slice();b[i]=val;
      if(b[0]<0||b[1]<0||b[2]<20||b[3]<20||b[0]+b[2]>doc.width+.001||b[1]+b[3]>doc.height+.001){
        inspect();throw Error('Box must fit the page and measure at least 20 × 20')
      }
      p.box=b;boxes();
    }));
    const row=el('div',sect,undefined,'row');
    button(row,'Duplicate',()=>{
      if(doc.panels.length>=80)throw Error('Maximum 80 panels');
      mark();const q=clone(p);q.letter=letter();q.box[0]=Math.min(q.box[0]+22,doc.width-q.box[2]);
      q.box[1]=Math.min(q.box[1]+22,doc.height-q.box[3]);doc.panels.push(q);selected=doc.panels.length-1;update()
    });
    button(row,'Remove',()=>{mark();doc.panels.splice(selected,1);selected=-1;update()});
    el('p',sect,'Reset keeps the box and visual style while clearing study inputs and annotations.');
    button(sect,'Reset for my inputs',()=>reset(p),'wide');
    button(sect,'Save this panel as template',async()=>{
      const d=await request('template',{...doc,panels:[p]});
      d.name=p.kind+' template';
      d.width=Math.max(120,Math.ceil(p.box[2]));d.height=Math.max(120,Math.ceil(p.box[3]));
      d.panels[0].box=[0,0,d.width,d.height];jsonDownload(d);
    },'wide');
  }
}
async function reset(p){
  const fresh=await request('reset',p);
  mark();doc.panels[doc.panels.indexOf(p)]=fresh;tab='Data';update();
}
function scalePage(w,h){
  if(!Number.isInteger(w)||!Number.isInteger(h)||Math.min(w,h)<120||Math.max(w,h)>6000)
    throw Error('Use whole page dimensions of 120–6000');
  const sx=w/doc.width,sy=h/doc.height;
  if(doc.panels.some(p=>p.box[2]*sx<20||p.box[3]*sy<20))throw Error('Page too small for these panels');
  for(const p of doc.panels)for(const key of ['box','reference_box'])
    if(p[key])p[key]=p[key].map((v,i)=>v*(i%2?sy:sx));
  doc.width=w;doc.height=h;
}
async function attach(f){
  const img=await imageFile(f);
  if(!canLeave())return;
  const factor=Math.min(1,6000/Math.max(img.width,img.height));
  const w=Math.round(img.width*factor),h=Math.round(img.height*factor);
  if(w<120||h<120)throw Error('Reference must be at least 120 × 120 pixels');
  let fresh=!doc.panels.length;
  if(!fresh)fresh=confirm('Start a blank page for this image? OK starts fresh. Cancel overlays it on the current page and scales the boxes. Undo restores the previous page.');
  const base=fresh?await request('blank'):doc;
  mark();doc=base;
  if(fresh){selected=-1;doc.name='Reference trace'}
  scalePage(w,h);doc.reference=img.src;
  $('opacity').value=fresh?88:45;drawing=fresh?'image':'';update();
}
function arrange(){
  if(!doc.panels.length||!canLeave())return;
  const val=prompt('Number of columns (1–12). This will reposition all panels.',Math.min(doc.panels.length,3));
  if(val===null)return;
  const cols=Number(val),rows=Math.ceil(doc.panels.length/cols);
  if(!Number.isInteger(cols)||cols<1||cols>12)throw Error('Choose 1–12 columns');
  const gap=10,w=(doc.width-gap)/cols,h=(doc.height-gap)/rows;
  if(Math.min(w,h)<gap+20)throw Error('Enlarge the page or change column count');
  mark();doc.panels.forEach((p,i)=>p.box=[gap+i%cols*w,gap+Math.floor(i/cols)*h,w-gap,h-gap]);update();
}
function notPending(){
  if(pending)throw Error('Apply pending edits in the panel inspector first')
}
$('save').onclick=guard(async()=>{
  notPending();await request('validate',doc);jsonDownload(doc);dirty=false;refresh();
});
$('template').onclick=guard(async()=>{
  notPending();jsonDownload(await request('template',doc));status('Blank layout downloaded');
});
$('open').onclick=()=>pick('.json',async f=>{
  const project=JSON.parse(await f.text());await request('validate',project);setProject(project);
});
$('reuse').onclick=()=>pick('.json',async f=>{
  if(!canLeave())return;
  const file=JSON.parse(await f.text());await request('validate',file);
  if(file.panels.length!==1)throw Error('Choose a single-panel template. Use Open for a full layout.');
  const fresh=await request('reset',file.panels[0]);
  if(current()?.source==='draft'){
    mark();Object.assign(current(),{kind:fresh.kind,profile:fresh.profile,params:fresh.params,assets:{},data:[]});
  }else{add(fresh.kind);Object.assign(current(),{profile:fresh.profile,params:fresh.params})}
  update();
});
for(const [id,name] of Object.entries({gallery:'gallery',paper:'paper',compartments:'compartments',uptake:'uptake',outcomes:'outcomes',new:'blank'}))
  $(id).onclick=guard(async()=>setProject(await request(name)));
$('resize').onclick=guard(()=>{if(canLeave()){mark();scalePage(+$('width').value,+$('height').value);update()}});
for(const k of ['notes','name'])$(k).onchange=()=>{mark();doc[k]=$(k).value;refresh()};
$('draw').onclick=()=>{if(!canLeave())return;drawing=drawing?'':'image';boxes();
  status(drawing?'Drag a rectangle, then choose its graph type':'Drawing cancelled')};
$('grid').onclick=guard(arrange);
$('search').oninput=library;
$('attach').onclick=()=>pick('image/png,image/jpeg,image/webp',attach);
$('detach').onclick=()=>{if(!canLeave())return;mark();doc.reference=null;drawing='';update()};
$('suggest').onclick=guard(async()=>{
  if(doc.panels.length)throw Error('Use Find panels on an empty reference page');
  const found=await request('regions',doc);
  mark();
  if(found.panels)doc.panels=found.panels;
  for(const box of found.boxes||[]){
    const p=blank('image',box);p.reference_box=box.slice();doc.panels.push(p);
  }
  drawing='';selected=0;tab='Data';update();
  $('match').textContent=found.match?'Matched '+found.match+'. Review the styles and supply new data.':
      doc.panels.length+' proposed regions. Check the boundaries and choose graph types.';
});
$('opacity').oninput=()=>{$('overlay').style.opacity=$('opacity').value/100};
document.addEventListener('paste',guard(async e=>{
  const item=[...e.clipboardData.items].find(i=>i.type.startsWith('image/'));
  if(item){e.preventDefault();await attach(item.getAsFile())}
}));
$('stage').ondragover=e=>e.preventDefault();
$('stage').ondrop=guard(async e=>{e.preventDefault();if(e.dataTransfer.files[0])await attach(e.dataTransfer.files[0])});
$('undo').onclick=()=>historyStep(true);$('redo').onclick=()=>historyStep(false);
$('zoom').onchange=fit;window.addEventListener('resize',fit);
window.onbeforeunload=e=>{if(dirty||pending){e.preventDefault();e.returnValue=''}};
$('export').onclick=guard(()=>{
  notPending();
  if(doc.panels.some(p=>p.source==='draft'))throw Error('Activate or remove all draft panels before exporting');
  const sources=new Set(doc.panels.map(p=>p.source));
  $('sourceNote').textContent=[sources.has('reference')?'Includes reference content. Check values, annotations and reuse rights.':'',
    sources.has('synthetic')?'Includes synthetic demonstration data.':'','The trace overlay is excluded.'].filter(Boolean).join(' ');
  $('inches').value=doc.width/220;
  $('exportDialog').showModal();
});
$('cancel').onclick=()=>$('exportDialog').close();
for(const btn of document.querySelectorAll('.format'))btn.onclick=guard(async()=>{
  const format=btn.textContent.toLowerCase();
  const blob=await request('render',{project:{...doc,reference:null},format,dpi:+$('dpi').value,inches:+$('inches').value},true);
  download(blob,doc.name+'.'+format);$('exportDialog').close();
});
document.onkeydown=e=>{
  if(!doc||$('exportDialog').open)return;
  if(e.key==='Escape'){drawing='';boxes();return}
  if(['INPUT','TEXTAREA','SELECT'].includes(e.target.tagName))return;
  if((e.metaKey||e.ctrlKey)&&e.key.toLowerCase()==='z'){e.preventDefault();historyStep(!e.shiftKey)}
};
guard(async()=>{
  lib=await request('catalog');$('total').textContent=Object.keys(lib).length;
  const layouts=await request('layouts');
  if(layouts.length){
    const picker=$('layouts');picker.hidden=false;
    opt(picker,'Saved layouts…','');
    layouts.forEach((name,i)=>opt(picker,name,i));
    picker.onchange=guard(async()=>{
      if(picker.value!=='')setProject(await request('layout',+picker.value));
      picker.value='';
    });
  }
  library();setProject(await request('gallery'));
})();
