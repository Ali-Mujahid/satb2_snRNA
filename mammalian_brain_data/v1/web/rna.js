const fields=['species','cell','region','age','condition','sex','unit','detail'],fieldLabels=['Species','Cell type','Tissue / region','Age or stage','Condition','Sex','Source unit','Source subgroup'];
let D,K,chosen,order,rowsums,tabRows,live,version=0,zoom=1,tx=0,ty=0;
function setupRNA(){
 $('moreBtn').onclick=()=>{$('more').classList.toggle('open');$('moreBtn').textContent=$('more').classList.contains('open')?'Hide tissue and sample filters ▴':'Tissue and sample filters ▾'};
 options('view',Object.keys(views).map(k=>[k,nice(k)+(views[k].bounds?'':' · tabular')]),'striatum');
 html('more',fields.slice(2).map((s,i)=>'<label>'+fieldLabels[i+2]+'<select id="'+s+'"></select></label>').join(''));
 $('view').onchange=()=>{study();if(active==='umap'&&!D.bounds)location.hash='dots';else refresh()};
 fields.forEach((s,i)=>$(s).onchange=()=>{const v=val(s);subsets(i,v);refresh()});
 $('reset').onclick=()=>{study();refresh()};$('unfilter').onclick=()=>{subsets(1,'');refresh()};
 for(const id of ['gene','palette'])$(id).onchange=refresh;
 for(const id of ['group','mode','pick'])$(id).onchange=dots;
 $('saveDots').onclick=()=>csv(tabRows,'SATB2_'+K+'_'+val('group'));
 $('saveMap').onclick=exportMap;$('svgDots').onclick=exportDots;
 $('plus').onclick=()=>{zoom=Math.min(16,zoom*1.5);render()};$('minus').onclick=()=>{zoom=Math.max(1,zoom/1.5);if(zoom===1)tx=ty=0;render()};$('fit').onclick=()=>{zoom=1;tx=ty=0;render()};
 const a=$('map');let drag;
 a.onpointerdown=e=>{drag=[e.clientX,e.clientY,tx,ty];a.setPointerCapture(e.pointerId)};
 a.onpointerup=a.onpointercancel=()=>{drag=null};
 a.onpointermove=e=>{if(!live)return;const b=a.getBoundingClientRect();if(drag){tx=drag[2]+(e.clientX-drag[0])/b.width;ty=drag[3]+(e.clientY-drag[1])/b.height;scheduleDraw();return}
 let x=Math.round((e.clientX-b.left)*a.width/b.width),y=Math.round((e.clientY-b.top)*a.height/b.height),i=0;
 for(let r=0;r<=7&&!i;r++)for(let j=-r;j<=r&&!i;j++)for(let k=-r;k<=r&&!i;k++)i=live.hit?.[(y+j)*a.width+x+k]||0;
 if(i){i--;let r=D.groups[order[i]];$('hint').textContent=[speciesName(r[0]),r[1],r[2],live.byClass?'':live.g+' '+plain(live.v[i])].filter(s=>s&&s!=='unknown').join(' · ')}
 };
 a.onpointerleave=()=>{$('hint').textContent='Hover for values. Drag to pan.'};
 window.addEventListener('resize',()=>{if(active==='umap'&&live)scheduleDraw()});
 study()
}
function study(){
 version++;K=val('view');D=views[K];live=null;zoom=1;tx=ty=0;
 options('gene',D.fields.concat([['cell','Cell type']]),'SATB2');options('pick',D.fields,'SATB2');
 fields.forEach((f,i)=>{const a=[...new Set(D.groups.map(r=>r[i]))].sort(sortText);$(f).parentNode.hidden=a.length===1&&a[0]==='unknown';options(f,[['','All'],...a.map(s=>[s,i===0?speciesName(s):s])],a.length===1?a[0]:'')});
 let groupings=[[0,1],[1],[0],[1,2],[2],[1,3],[3],[1,4],[4],[1,7],[7],[1,6],[6],[1,5],[5],[0,2],[0,3],[0,1,2],[0,1,3],[1,2,4]];
 options('group',groupings.filter(a=>a.every(i=>!$(fields[i]).parentNode.hidden)).map(a=>[a.join('-'),a.map(i=>fieldLabels[i]).join(' × ')]),D.species.length>1?'0-1':'1');
 options('mode',D.signed?['Mean value']:['Dot plot','Positive (%)','Mean value']);
 order=new Uint16Array(D.n);let begin=0;
 D.groups.forEach((r,j)=>{order.fill(j,begin,begin+r[8]);begin+=r[8]});if(begin!==D.n)throw Error('Row count mismatch');
 subsets(-1,'')
}
const sortText=(a,b)=>a.localeCompare(b,'en',{numeric:true});
function subsets(i,v){
 let cur=fields.map(val);if(i>=0)cur[i]=v;
 const match=(r,skip)=>cur.every((t,j)=>!t||j===skip||r[j]===t);
 if(!D.groups.some(r=>match(r,-1)))cur=cur.map((t,j)=>i===j?t:'');
 fields.forEach((id,j)=>{
  let available=new Set(D.groups.filter(r=>match(r,j)).map(r=>r[j]));
  const el=$(id);for(const opt of el.options)opt.disabled=opt.value!==''&&!available.has(opt.value);
  el.value=cur[j];
 });
 chosen=Uint8Array.from(D.groups,r=>Number(match(r,-1)))
}
function pool(indices){
 const m=new Map;
 D.groups.forEach((r,idx)=>{
  if(!chosen[idx])return;
  const name=indices.map(i=>i===0?speciesName(r[i]):r[i]).join(' · ');
  if(!m.has(name))m.set(name,{name,n:0,tag:r[1],g:genes.map(()=>({n:0,h:0,s:0}))});
  let q=m.get(name);q.n+=r[8];q.g.forEach((t,j)=>{const i=9+2*j;if(r[i+1]==null)return;t.n+=r[8];t.h+=r[i]??0;t.s+=r[i+1]})
 });
 return [...m.values()].map(q=>{q.g.forEach(t=>{t.mean=t.n?t.s/t.n:null;t.pct=t.n&&!D.signed?100*t.h/t.n:null});return q})
}
function refresh(){
 let r=pool([])[0];if(!r)return;
 const t=r.g[0],source=data.studies.find(s=>s.view===K||s.view===(K.startsWith('sheep')?'Sheep':K));
 let ageLabel=K==='develop'?'Time points use separate species scales.':K==='EAE'?'Ages in days.':K.startsWith('aging_')||K.startsWith('PFC_')?'Ages in years.':K==='lemur_axis'?'Mixed hypothalamus–pituitary sample.':K==='M1'?'Mouse units are pools.':'';
 html('context','<b>'+count(r.n)+' profiles</b><span>'+esc(D.signed?'Signed scores only':pct(t.pct)+' SATB2 positive')+'</span><span>'+esc(ageLabel)+'</span>'+(source?'<a target="_blank" rel="noopener" href="'+esc(source.link)+'">Source study ↗</a>':''));
 if(active==='dots'){dots();return}
 show('palbox',val('gene')!=='cell');$('mapTitle').textContent=(val('gene')==='cell'?'Cell types':val('gene'))+' · '+nice(K);
 let idx=Math.max(0,genes.indexOf(val('gene'))),sig=r.g[idx],showGene=genes[idx];let gr=pool([1]).sort((a,b)=>(b.g[idx].pct??b.g[idx].mean??-Infinity)-(a.g[idx].pct??a.g[idx].mean??-Infinity));
 html('kpi','<small>'+showGene+(D.signed?' · mean score':' · detected')+'</small><strong>'+(D.signed?plain(sig.mean):pct(sig.pct))+'</strong><span class="note">'+(D.signed?'Mean of '+count(sig.n)+' profiles':count(sig.h)+' of '+count(sig.n)+' measured profiles · mean '+plain(sig.mean))+'</span>');
 html('sortTitle',D.signed?'Mean by cell type':'Detection by cell type');
 let max=Math.max(...gr.map(q=>Math.abs(q.g[idx].mean??0)),1e-10);
 html('ranking',gr.map(q=>{
  let t=q.g[idx],w=D.signed?Math.abs(t.mean||0)/max*100:(t.pct||0);
  return '<button data-cell="'+esc(q.tag)+'" '+(q.tag===val('cell')?'class="active"':'')+'><span><i class="swatch" style="background:'+classColor(q.tag)+'"></i>'+esc(q.name)+' <small style="letter-spacing:0">'+count(q.n)+'</small></span><span>'+(D.signed?plain(t.mean):pct(t.pct))+'</span><span class="track"><b style="width:'+w+'%"></b></span></button>'
 }).join(''));
 $('ranking').querySelectorAll('button').forEach(b=>b.onclick=()=>{subsets(1,b.dataset.cell===val('cell')?'':b.dataset.cell);refresh()});
 if(!D.bounds){live=null;version++;html('mapMsg','<p>No source UMAP was released for this view.</p><button data-page="dots">Compare marker genes</button>');$('saveMap').disabled=true;html('mapLegend','');return}
 loadMap()
}
function dots(){
 let ids=val('group').split('-').map(Number),m=val('mode'),hl=val('pick');
 let rows=pool(ids).sort((a,b)=>sortText(a.name,b.name));const showIdx=D.fields.map(g=>genes.indexOf(g));
 let max=genes.map((g,j)=>Math.max(1e-14,...rows.map(r=>Math.abs(r.g[j].mean||0))));
 tabRows=[[$('group').selectedOptions[0].text,'profiles',...D.fields.flatMap(g=>[g+'_n',g+'_pct',g+'_mean'])]];
 let head=[$('group').selectedOptions[0].text,'N',...D.fields];
 let cells=rows.map(r=>{tabRows.push([r.name,r.n,...showIdx.flatMap(j=>[r.g[j].n,r.g[j].pct,r.g[j].mean])]);return [r.name,count(r.n),...showIdx.map(j=>r.g[j])]});
 table('dotchart',head,cells,(x,i,j)=>{
  if(j<2)return '<td>'+esc(x)+'</td>';let gene=head[j],color=gene===hl?'#c94927':'#075d7b',strength=Math.abs(x.mean||0)/max[genes.indexOf(gene)];
  let title=gene+' · '+count(x.n)+' measured · mean '+plain(x.mean)+(D.signed?'':' · '+pct(x.pct)+' positive');
  let mark=m==='Mean value'?plain(x.mean):m==='Positive (%)'?pct(x.pct):!x.n?'–':x.h===0?'0':'<i style="width:'+33*Math.sqrt(x.pct/100)+'px;aspect-ratio:1;background:'+color+';opacity:'+(0.19+.81*strength)+'"></i>';
  return '<td title="'+esc(title)+'" aria-label="'+esc(title)+'" style="'+(m!=='Dot plot'&&gene===hl?'color:#ad421d;font-weight:600':'')+'">'+mark+'</td>'
 });
 $('dotlegend').textContent=rows.length+' groups · '+(D.signed?'Signed source scores. Percent positive is undefined.':m==='Dot plot'?'Area shows percent positive. Darker shades indicate a higher mean within each gene. Orange highlights '+hl+'. Hover for values.':'Includes measured zeros. Source scales differ across datasets.')
}
const classColor=c=>{let i=Math.max(0,[...$('cell').options].findIndex(x=>x.value===c)-1);return coloring[i]||'#'+ramp(['#335175','#4aa3ab','#727b23','#c45c34','#894187','#335175'],(i*.61803399)%1).map(x=>x.toString(16).padStart(2,'0')).join('')};
const palettes={Ember:['#f5b545','#e87429','#c63732','#801947','#310f42'],Ocean:['#76c9de','#319bb8','#007998','#15498c','#06183c'],Violet:['#e4b7f9','#be86de','#a050bb','#642193','#35154f'],Viridis:['#481666','#365c8c','#208f8b','#60c265','#f1e533']};
async function field(d,key){
 let items=d.parts[key];let parts=await Promise.all(items.map(async([idx,pos,n])=>(await resource(d.blobs[idx])).subarray(pos,pos+n)));
 let bytes=new Uint8Array(await unzip(parts).arrayBuffer()),w=bytes.length/d.n;
 if(w!==(key==='x'||key==='y'?2:4))throw Error('Invalid map array length');
 let o=new Uint8Array(bytes.length);for(let j=0;j<w;j++)for(let i=0;i<d.n;i++)o[i*w+j]=bytes[j*d.n+i];return w===2?new Uint16Array(o.buffer):new Float32Array(o.buffer)
}
async function loadMap(){
 const mark=++version,d=D,g=val('gene'),byClass=g==='cell';
 if(live?.d===D&&live.g===g){live.max=null;render();return}
 $('saveMap').disabled=true;html('mapMsg','Loading verified coordinates…');
 try{
  let [x,y,v]=await Promise.all([live?.d===d?live.x:field(d,'x'),live?.d===d?live.y:field(d,'y'),byClass?null:field(d,g)]);
  if(mark!==version||d!==D)return;
  live={x,y,v,byClass,g,d,max:null};render();html('mapMsg','');$('saveMap').disabled=false
 }catch(e){if(mark===version){html('mapMsg',esc(e.message)+'<button id="retry">Retry</button>');$('retry').onclick=loadMap}}
}
function rgb(s){return [1,3,5].map(j=>parseInt(s.substring(j,j+2),16))}
function ramp(colors,t){
 let v=Math.max(0,Math.min(.99999,t))*(colors.length-1),k=Math.floor(v),b=rgb(colors[k]),c=rgb(colors[k+1]);return b.map((x,j)=>Math.round(x+(v-k)*(c[j]-x)))
}
let frame;function scheduleDraw(){cancelAnimationFrame(frame);frame=requestAnimationFrame(render)}
function render(){
 if(active!=='umap'||!live||live.d!==D||live.g!==val('gene'))return;
 const a=$('map'),w=a.width=1500,h=a.height=innerWidth<560?1450:960,c=a.getContext('2d'),[x1,x2,y1,y2]=D.bounds,s=Math.min((w-55)/(x2-x1),(h-55)/(y2-y1))*zoom;
 const m=live,signed=D.signed,pal=palettes[val('palette')];
 let X=w/2+w*tx,Y=h/2+h*ty,sx=s*(x2-x1)/65535,sy=s*(y2-y1)/65535;
 if(!m.max&&!m.byClass){
  let z=[];for(let i=0;i<D.n;i++)if(chosen[order[i]]&&m.v[i]&&Number.isFinite(m.v[i]))z.push(Math.abs(m.v[i]));
  let arr=Float32Array.from(z);arr.sort();m.max=arr[Math.floor(arr.length*.99)]||1
 }
 const colors=Array.from({length:256},(_,i)=>signed?ramp(['#15659b','#ebeff2',pal[2],pal[4]],i/255):ramp(pal,i/255));
 const plot=c.createImageData(w,h),pixels=plot.data,hit=m.hit=new Uint32Array(w*h),bg=[197,210,220];
 let classes=m.byClass?D.groups.map(r=>rgb(classColor(r[1]))):null;
 let n=0;for(let j=0;j<chosen.length;j++)if(chosen[j])n+=D.groups[j][8];
 let radius=n<3500?5:n<35000?3:n<300000?2:1,rank=new Int16Array(w*h);rank.fill(-1);
 const brush=[];for(let j=-radius;j<=radius;j++)for(let i=-radius;i<=radius;i++)if(i*i+j*j<=radius*radius+.2)brush.push(j*w+i);
 for(let i=0;i<D.n;i++){
  const j=order[i];if(!chosen[j])continue;
  const x=Math.round(X+(m.x[i]-32767.5)*sx),y=Math.round(Y-(m.y[i]-32767.5)*sy);
  if(x<radius||x>=w-radius||y<radius||y>=h-radius)continue;
  const v=m.byClass?0:m.v[i];if(!Number.isFinite(v))continue;
  const grade=m.byClass?0:v===0&&!signed?0:1+Math.min(255,Math.floor(Math.abs(v)/m.max*255));
  const color=m.byClass?classes[j]:grade===0?bg:colors[signed?Math.round(127.5+Math.sign(v)*(grade-1)/2):grade-1],loc=x+y*w;
  for(let u=0;u<brush.length;u++){const p=loc+brush[u];if(rank[p]>grade)continue;rank[p]=grade;hit[p]=i+1;let offset=p*4;pixels[offset]=color[0];pixels[offset+1]=color[1];pixels[offset+2]=color[2];pixels[offset+3]=255}
 }
 c.putImageData(plot,0,0);
 if(m.byClass){html('mapLegend','Cell type colours follow the list. Select a row to isolate one label.');return}
 html('mapLegend',(signed?'<span>−'+plain(m.max)+'</span>':'<span><i class="swatch" style="background:#c5d2dc"></i>Zero</span><span>0+</span>')+'<span class="legendbar" style="background:linear-gradient(to right,'+(signed?['#15659b','#ebeff2',pal[2],pal[4]]:pal).join(',')+')"></span><span>'+plain(m.max)+'+</span><label style="display:flex;align-items:center">Cap<input type="number" step="any" min="0" id="cap" value="'+Number(m.max.toPrecision(5))+'"></label><button id="auto" class="bare">Auto · 99th percentile</button>');
 $('cap').onchange=()=>{let x=Number(val('cap'));if(x>0&&Number.isFinite(x))m.max=x;render()};$('auto').onclick=()=>{m.max=null;render()}
}
function exportMap(){
 if(!live)return;
 const a=$('map'),b=document.createElement('canvas'),c=b.getContext('2d');b.width=a.width;b.height=a.height+218;c.fillStyle='#fff';c.fillRect(0,0,b.width,b.height);c.fillStyle='#153547';c.font='bold 34px sans-serif';c.fillText($('mapTitle').textContent,36,49,1430);c.font='25px sans-serif';c.fillText(fields.map((f,i)=>val(f)&&val(f)!=='unknown'?fieldLabels[i]+' '+val(f):'').filter(Boolean).join('  ·  ')||'All profiles',36,92,1430);c.drawImage(a,0,107);
 const y=b.height-59;c.fillStyle='#153547';c.font='25px sans-serif';
 if(live.byClass){
  const labels=[...new Set(D.groups.filter((r,i)=>chosen[i]).map(r=>r[1]))];let more=Math.ceil(labels.length/4)*34;
  const e=document.createElement('canvas');e.width=b.width;e.height=b.height+more;let q=e.getContext('2d');q.fillStyle='white';q.fillRect(0,0,e.width,e.height);q.drawImage(b,0,0);q.font='20px sans-serif';labels.forEach((v,i)=>{let x=32+i%4*365,t=y+Math.floor(i/4)*34;q.fillStyle=classColor(v);q.fillRect(x,t-16,16,16);q.fillStyle='#153547';q.fillText(v,x+22,t,330)});e.toBlob(blob=>save(blob,K+'_classes.png'));return
 }
 const grad=c.createLinearGradient(360,0,790,0),pal=palettes[val('palette')];(D.signed?['#15659b','#ebeff2',pal[2],pal[4]]:pal).forEach((col,i,p)=>grad.addColorStop(i/(p.length-1),col));
 c.fillText(D.signed?'−'+plain(live.max):'Grey = zero       0+',38,y+12);c.fillStyle=grad;c.fillRect(360,y-12,430,23);c.fillStyle='#153547';c.fillText(plain(live.max)+'+     ·     '+$('context').querySelector('b').textContent,812,y+12);b.toBlob(blob=>save(blob,K+'_'+live.g+'.png'))
}
function exportDots(){
 const rows=tabRows.slice(1),fieldsUsed=D.fields,unit=val('mode');
 const title=nice(K)+' · '+unit,legend=D.signed?'Signed source means. Percent positive is undefined.':unit==='Dot plot'?'Area = positive fraction. Colour intensity = mean within gene. Highlight = '+val('pick')+'.':'All measured profiles, including zeros. Dashes indicate no measurement.';
 const filter=fields.map((f,i)=>val(f)&&val(f)!=='unknown'?fieldLabels[i]+' '+val(f):'').filter(Boolean).join('   ·   ')||'All profiles';
 const left=Math.max(280,Math.max(...rows.map(r=>r[0].length))*8+138),width=Math.max(1050,left+fieldsUsed.length*105+32,filter.length*8.1+60),height=152+rows.length*39+56;
 let s='<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+width+' '+height+'"><rect width="100%" height="100%" fill="white"/><g fill="#153547" font-family="Helvetica,Arial,sans-serif">';
 function label(x,y,t,z=14,align='start',bold=false){return '<text x="'+x+'" y="'+y+'" font-size="'+z+'" text-anchor="'+align+'" font-weight="'+(bold?'700':'400')+'">'+esc(t)+'</text>'}
 s+=label(24,36,title,23,'start',true)+label(24,65,filter)+label(24,91,legend)+label(24,132,tabRows[0][0],14,'start',true)+label(left-15,132,'Profiles',14,'end',true);
 const max=fieldsUsed.map((g,j)=>Math.max(1e-14,...rows.map(r=>Math.abs(r[4+j*3]||0))));
 fieldsUsed.forEach((g,j)=>s+=label(left+52+105*j,132,g,14,'middle',true));
 rows.forEach((r,i)=>{
  let y=166+i*39;
  s+='<path d="M24 '+(y-24)+' H'+(width-20)+'" stroke="#d7e3e7"/>'+label(24,y,r[0])+label(left-15,y,count(r[1]),13,'end');
  fieldsUsed.forEach((g,j)=>{
   const p=r[3+j*3],v=r[4+j*3],x=left+52+105*j;
   if(unit==='Dot plot'&&p>0)s+='<circle cx="'+x+'" cy="'+(y-5)+'" r="'+16*Math.sqrt(p/100)+'" fill="'+(g===val('pick')?'#c94927':'#075d7b')+'" fill-opacity="'+(.19+.81*v/max[j])+'"><title>'+esc(g+' · '+pct(p)+' · mean '+plain(v))+'</title></circle>';
   else s+=label(x,y,unit==='Mean value'?plain(v):pct(p),13,'middle')
  })
 });
 s+=label(24,height-21,'SATB2 across mammalian brains   ·   '+K+'   ·   '+count(pool([])[0].n)+' profiles',13)+'</g></svg>';
 save(new Blob([s],{type:'image/svg+xml;charset=utf-8'}),'SATB2_'+K+'_'+val('group')+'.svg')
}
