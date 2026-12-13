dataReady.then(()=>{
'use strict';
const $=id=>document.getElementById(id), fmt=n=>n.toLocaleString('en-US'), val=n=>n===0?'0':Number(n.toPrecision(4)).toString(),esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const names={cell_type:'Cell type',fine_type:'Detailed label',stage:'Developmental stage',region:'Brain region',sex:'Sex',age:'Source age',condition:'Condition',assay:'Assay',cohort:'Cohort',unit_id:'Donor, pool or sample',suspension:'Cell or nucleus'};
const rank=['U-Cortex','AllenVIS','U-Prenatal','U-Embryo','U-HipLife','U-Aging','PFC-lifespan','CX213','U-HipAxis','U-Motor','U-Regions','U-AntiM','U-AntiH','Biopsy'];
const priority=d=>rank.includes(d.code)?rank.indexOf(d.code):100;
datasets.sort((a,b)=>priority(a)-priority(b)||a.title.localeCompare(b.title));
let current=null,md,values,X,Y,filters={},columns={},results=[],selection='',file=null;
const qs=new URLSearchParams(location.search);
function populate(target){
 let k=$('search').value.toLowerCase(),items=datasets.filter(d=>d.species===$('species').value&&[d.title,d.study,d.code,d.dataset,d.notes,d.source,d.search_terms].join(' ').toLowerCase().includes(k));
 $('ds').replaceChildren(...items.map(d=>new Option(d.code+' · '+d.title+(d.mapped?'':' [table]'),d.code)));
 $('dlabel').textContent='Dataset  ·  '+items.length+' matches';
 $('nomatch').hidden=!!items.length;
 if(items.some(d=>d.code===target))$('ds').value=target;
}
function change(){
 let d=datasets.find(d=>d.code===$('ds').value); if(!d)return;pickGeometry=null;$('pin').hidden=true;$('inspect').textContent='';if(location.protocol!=='file:')history.replaceState(null,'','?ds='+encodeURIComponent(d.code)); current=d; md=null; markerData={};chosen=null;
 $('gene').replaceChildren(new Option(d.gene,d.gene));$('status').textContent='Loading panel…';$('cells').disabled=true;$('maxval').value='';
 for(let k of ['display','panel','dot','group'])$(k).replaceChildren();
 $('svg').disabled=$('dotcsv').disabled=true;
 $('sub').textContent=d.species+'   /   '+d.gene+'   /   '+d.code+'   /   '+d.source;
 $('title').textContent=d.title; $('method').textContent=fmt(d.rows)+' profiles   ·   '+d.cell_types+' source labels   ·   '+d.regions+' region labels   ·   '+d.value_scale;
 $('warning').textContent=(d.code==='Biopsy'?'Uneven library quality. Two low-complexity libraries. Unannotated exploratory view. ':'')+(d.notes||'')+' Compare within this dataset. Detection varies with sequencing depth.';
 $('reference').innerHTML='<a href="'+esc(d.link)+'" target="_blank" rel="noopener">Open source ↗</a>';
 for(let k of ['other','mainfilters','numbers','rows','detail','annotation'])$(k).replaceChildren();
 $('load').hidden=false;$('load').textContent='Loading '+fmt(d.rows)+' profiles…';
 $('only').checked=$('focus').checked=false;
 let c=$('canvas');c.getContext('2d').clearRect(0,0,c.width,c.height);$('png').disabled=$('csv').disabled=true;
 requestData('map',d.code);
}
function requestData(kind,code){
 const fail=e=>{if(code!==current.code)return;$(kind==='map'?'load':'status').textContent='Could not load '+kind+'. '+e};
 if(window.loadPack){window.loadPack(kind,code).catch(fail);return}
 let tag=document.createElement('script');tag.src=(kind==='map'?'points/':'genes/')+code+'.js';tag.onerror=()=>fail('Check the local files.');tag.onload=()=>tag.remove();document.body.append(tag);
}
async function satb2Receive(info,b64){
 if(current.code!==info.code)return;
 try{
 const b=typeof b64!=="string"?b64:Uint8Array.from(atob(b64),c=>c.charCodeAt(0)),buf=await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
 if(current.code!==info.code)return;
 const n=info.n;md=info;values=new Float32Array(buf,0,n);X=new Uint16Array(buf,4*n,n);Y=new Uint16Array(buf,6*n,n);
 let off=8*n;filters={};columns={};
 for(let size of [2,1])for(let [f,cats] of Object.entries(md.fields)){
  if(cats.length<2||(cats.length>255?2:1)!==size)continue;
  columns[f]=size===2?new Uint16Array(buf,off,n):new Uint8Array(buf,off,n);off+=size*n;
 }
 if(off!==buf.byteLength)throw new Error('Array length mismatch');
 for(let k of ['cell_type','fine_type','region','stage','sex','condition','age','cohort','unit_id','suspension','assay']){
  if(!md.fields[k])continue;
  let arr=md.fields[k],wrap=document.createElement('div'),lab=document.createElement('label'),s=document.createElement('select');
  lab.textContent=names[k];s.id='filter-'+k;lab.htmlFor=s.id;
  s.add(new Option('All ('+arr.length+')','-1'));
  arr.map((v,i)=>[v,i]).sort((a,b)=>String(a[0]).localeCompare(String(b[0]),'en',{numeric:true})).forEach(([v,i])=>s.add(new Option(v,i)));
  if(arr.length===1){s.value=0;s.disabled=true}
  filters[k]=s;wrap.append(lab,s);$(['cell_type','fine_type','region','stage','sex'].includes(k)?'mainfilters':'other').append(wrap);
  s.onchange=()=>{if(k==='cell_type'&&columns.fine_type)filters.fine_type.value='-1';draw()};
 }
 markerData={[current.gene]:[values,md.cap]};$('csv').disabled=false;
 $('group').replaceChildren(...Object.keys(names).filter(k=>md.fields[k]&&k!=='unit_id').map(k=>new Option(names[k],k)));
 if(!$('group').options.length)$('group').add(new Option('All profiles','cell_type'));
 renderPanel();if(current.panel!==false)requestData('genes',info.code);else $('status').textContent='Companion genes unavailable';
 draw();
 }catch(e){$('load').textContent='Unable to open data. Use a current browser with local decompression support. '+e}
}
function draw(){
 if(!md)return;
 const g=$('gene').value;if(!markerData[g])return;
 values=markerData[g][0];md.cap=+ $('maxval').value>0?+$('maxval').value:markerData[g][1];
 $('cap').textContent='≥ '+val(md.cap);$('display').textContent=g+'   /   '+current.code+'    ·    '+current.value_scale;
 $('sub').textContent=[current.species,g,current.code,current.source].join('   /   ');
 const stopsHex=palette();$('range').style.background='linear-gradient(to right,'+stopsHex.join(',')+')';
 document.querySelector('.zero').style.background=$('zero').value;
 const c=$('canvas'),ctx=c.getContext('2d'),n=md.n,w=c.width,h=c.height;
 const sel=Object.entries(filters).filter(([k,s])=>+s.value>=0&&columns[k]).map(([k,s])=>[k,+s.value]);
 selection=sel.map(([k,v])=>md.fields[k][v]).join(' · ')||'All profiles';
 const subset=sel.filter(([k,v])=>k!=='cell_type').map(([k,v])=>[columns[k],v]),by=columns.cell_type,ct=filters.cell_type?+filters.cell_type.value:-1;
 let l=Infinity,b=Infinity,r=-Infinity,t=-Infinity,num=0,mapped=0,pos=0,total=0;
 const cats=md.fields.cell_type||['Unannotated'];let rr=cats.map((name,i)=>({name,i,n:0,p:0,sum:0})),active=new Uint8Array(n),zoom=$('focus').checked;
 chosen=new Uint8Array(n);let only=$("only").checked;
 rows:for(let i=0;i<n;i++){
  for(let j=0;j<subset.length;j++)if(subset[j][0][i]!==subset[j][1])continue rows;
  let q=by?by[i]:0,v=values[i],z=rr[q];z.n++;z.sum+=v;if(v>0)z.p++;
  if(ct>=0&&q!==ct)continue;
  chosen[i]=1;num++;total+=v;if(v>0)pos++;
  if(X[i]===65535)continue;mapped++;
  if(only&&!v)continue;
  active[i]=1;
  l=Math.min(l,X[i]);r=Math.max(r,X[i]);b=Math.min(b,Y[i]);t=Math.max(t,Y[i]);
 }
 if(!zoom||!isFinite(l)){l=65535;r=0;b=65535;t=0;for(let i=0;i<n;i++)if(X[i]!==65535){l=Math.min(l,X[i]);r=Math.max(r,X[i]);b=Math.min(b,Y[i]);t=Math.max(t,Y[i])}}
 const scale=Math.min((w-120)/Math.max(r-l,500),(h-105)/Math.max(t-b,500)),ox=w/2-(l+r)*scale/2,oy=h/2+(b+t)*scale/2;
 ctx.fillStyle='white';ctx.fillRect(0,0,w,h);
 const pal=colourRamp(stopsHex);
 const tr=$('transform').value==='log'?Math.log1p:x=>x;
 let bucket=new Uint8Array(n),size=mapped>400000?2:mapped>70000?3:mapped>15000?4:6;
 size*=+$("size").value;
 for(let i=0;i<n;i++)if(active[i]&&values[i]>0)bucket[i]=Math.max(1,Math.min(255,Math.round(255*tr(values[i])/tr(md.cap))));
 for(let pass=0;pass<4;pass++){
  ctx.globalAlpha=(pass===0?.65:1)*+$('alpha').value;ctx.fillStyle=$('zero').value;
  for(let i=0;i<n;i++){
   if(!active[i])continue;
   let k=bucket[i];if((k===0?0:k<85?1:k<170?2:3)!==pass)continue;
   if(k)ctx.fillStyle=pal[k];
   let x=Math.round(ox+scale*X[i]),y=Math.round(oy-scale*Y[i]),s=size+(k?1:0);ctx.fillRect(x-s/2,y-s/2,s,s)
  }
 }
 pickGeometry={active,ox,oy,scale,size};$('pin').hidden=true;$('inspect').textContent=mapped?'Click a point to inspect its expression values and annotations.':'';
 ctx.globalAlpha=1;
 ctx.fillStyle='#526976';ctx.font='22px sans-serif';ctx.fillText('UMAP 1   →',36,h-20);ctx.save();ctx.translate(26,h-47);ctx.rotate(-Math.PI/2);ctx.fillText('UMAP 2   →',0,0);ctx.restore();
 $('numbers').innerHTML=[[fmt(num),'Selected'],[fmt(pos),'Positive'],[num?(100*pos/num).toFixed(2)+'%':'—','Detection'],[num?val(total/num):'—','Mean · source scale']].map(([v,k])=>'<div><b>'+v+'</b><small>'+k+'</small></div>').join('');
 $('load').hidden=active.includes(1);$('load').textContent=!num?'No profiles match these filters.':!mapped?'No verified UMAP for these profiles. Expression is available below.':'No positive cells to display.';
 $('png').disabled=!$('load').hidden;$('detail').textContent=selection;
 $('annotation').textContent=fmt(mapped)+' of '+fmt(num)+' selected profiles have coordinates. '+(current.embedding||'')+' · '+$('transform').selectedOptions[0].text+' colour scale. '+(+$('maxval').value>0?'Custom cap.':'Capped at the dataset’s positive 99th percentile.');
 results=rr.filter(a=>a.n).sort((a,b)=>b.p/b.n-a.p/a.n||b.n-a.n);
 $('rows').innerHTML=results.map(a=>'<tr><td><button data-type="'+a.i+'">'+esc(a.name)+'</button></td><td>'+fmt(a.n)+'</td><td>'+fmt(a.p)+'</td><td class="dist" style="--w:'+100*a.p/a.n+'%">'+(100*a.p/a.n).toFixed(2)+'</td><td>'+val(a.sum/a.n)+'</td><td>'+(a.p?val(a.sum/a.p):'—')+'</td></tr>').join('');
 $('cells').disabled=!num;drawDots();
}
$('rows').onclick=e=>{if(e.target.dataset.type!==undefined&&filters.cell_type){filters.cell_type.value=e.target.dataset.type;draw();$('numbers').scrollIntoView({behavior:'smooth'})}};
$('reset').onclick=()=>{for(const s of Object.values(filters))if(!s.disabled)s.value=-1;$('only').checked=$('focus').checked=false;draw()};
$('only').onchange=$('focus').onchange=draw;
$('species').onchange=()=>{$('search').value='';populate();change()};
$('search').oninput=()=>{populate(current?.code);if($('ds').value&&$('ds').value!==current?.code)change()};
$('ds').onchange=change;
function download(blob,name){let link=document.createElement('a');link.href=URL.createObjectURL(blob);link.download=name;link.click();setTimeout(()=>URL.revokeObjectURL(link.href),4000)}
$('csv').onclick=()=>{const q=v=>'"'+String(v).replaceAll('"','""')+'"';download(new Blob([['dataset,gene,filters_excluding_type,cell_type,n,positive,pct_positive,mean_value,positive_mean,unit',...results.map(a=>[current.code,$("gene").value,Object.entries(filters).filter(([k,s])=>k!=='cell_type'&&+s.value>=0).map(([k,s])=>k+'='+md.fields[k][+s.value]).join(' | '),a.name,a.n,a.p,100*a.p/a.n,a.sum/a.n,a.p?a.sum/a.p:"",current.value_scale].map(q).join(','))].join('\n')],{type:'text/csv'}),current.code+'.csv')};
$('png').onclick=()=>{
 let c=document.createElement('canvas');c.width=1600;c.height=1230;let a=c.getContext('2d');a.fillStyle='white';a.fillRect(0,0,1600,1230);a.fillStyle='#152e3e';a.font='bold 34px sans-serif';a.fillText([$("gene").value,current.species,current.code,current.title].join('   ·   '),42,53,1510);
 a.font='26px sans-serif';a.fillText(selection+($('only').checked?'   ·   positives shown':''),42,100,1500);a.drawImage($('canvas'),0,114);
 let gr=a.createLinearGradient(46,0,430,0);palette().forEach((col,i,list)=>gr.addColorStop(i/(list.length-1),col));a.fillStyle=gr;a.fillRect(46,1140,384,18);a.fillStyle='#253d4d';a.font='22px sans-serif';a.fillText('>0',46,1195);a.fillText('≥ '+val(md.cap),366,1195);
 a.fillText(current.value_scale+'   ·   '+$('transform').selectedOptions[0].text+' scale   ·   zero '+$('zero').value,490,1154,1060);a.fillText(Array.from($('numbers').children).map(k=>k.children[1].textContent+' '+k.children[0].textContent).join('     '),490,1195,1060);
 c.toBlob(b=>download(b,current.code+'_'+$('gene').value+'_'+selection.slice(0,65).replace(/[^a-z0-9]+/gi,'-')+'.png'))
};
let markerData={},chosen=null,dotTable=[],vector='';
const palettes={Lagoon:['#35adab','#116a91','#503497','#9d154e'],Viridis:['#440154','#33638d','#28ae80','#fde725'],Inferno:['#220c4d','#982c80','#ed6925','#f6e558'],Blue:['#87c8de','#4389be','#1f5a9c','#123264']};
function palette(){return palettes[$('palette').value]||[$('low').value,$('high').value]}
function colourRamp(hex){
 const stops=hex.map(s=>s.slice(1).match(/../g).map(t=>parseInt(t,16)));
 return Array.from({length:256},(_,i)=>{let a=i*(stops.length-1)/255,k=Math.min(stops.length-2,Math.floor(a));return 'rgb('+stops[k].map((e,z)=>Math.round(e+(stops[k+1][z]-e)*(a-k))).join(',')+')'});
}
$('palette').onchange=()=>{let z=palette();$('low').value=z[0];$('high').value=z.at(-1);draw()};
for(let k of ['high','low'])$(k).onchange=()=>{$('palette').value='Custom';draw()};
for(let k of ['zero','size','alpha','maxval','transform'])$(k).onchange=draw;
$('gene').onchange=()=>{$('maxval').value='';draw()};
$('panel').onchange=$('labels').onchange=$('group').onchange=drawDots;
$('dot').onclick=e=>{let k=e.target.dataset.gene;if(markerData[k]){$('gene').value=k;$('gene').onchange();$('display').scrollIntoView({behavior:'smooth'})}};
function renderPanel(){
 const genes=Object.keys(markerData);
 $('gene').replaceChildren(...genes.map(g=>new Option(g,g)));
 $('panel').innerHTML=genes.map(g=>'<label><input type="checkbox" checked value="'+esc(g)+'"> '+esc(g)+'</label>').join('');
}
async function satb2Genes(info,payload){
 if(!md||current.code!==info.code)return;
 try{
  const bytes=typeof payload==='string'?Uint8Array.from(atob(payload),c=>c.charCodeAt(0)):payload;
  const buf=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
  if(!md||current.code!==info.code)return;
  if(md.n!==info.n)throw Error('Row count mismatch');
  let off=0,extra={};
  for(let [g,[typ,cap]] of Object.entries(info.genes)){
   const T={'u1':Uint8Array,'<u2':Uint16Array,'<f4':Float32Array}[typ],a=new T(buf,off,info.n);
   off+=Math.ceil(a.byteLength/4)*4;extra[g]=[a,cap];
  }
  if(buf.byteLength!==off)throw Error('Marker length mismatch');
  Object.assign(markerData,extra);renderPanel();$('status').textContent=Object.keys(markerData).length+' genes available in this view';drawDots();
 }catch(e){$('status').textContent='Panel unavailable. '+e}
}
function drawDots(){
 if(!md||!chosen)return;
 const key=$('group').value,labels=md.fields[key]||['All profiles'],by=columns[key],genes=Array.from($('panel').querySelectorAll('input:checked'),x=>x.value),arrays=genes.map(k=>markerData[k][0]);
 const rows=labels.map(name=>({name,n:0,p:new Uint32Array(genes.length),sum:new Float64Array(genes.length)}));
 for(let i=0;i<md.n;i++)if(chosen[i]){
  let r=rows[by?by[i]:0];r.n++;
  for(let j=0;j<genes.length;j++){let v=arrays[j][i];if(v>0){r.sum[j]+=v;r.p[j]++}}
 }
 const groups=rows.filter(r=>r.n).sort((a,b)=>a.name.localeCompare(b.name,'en',{numeric:true}));
 $('svg').disabled=$('dotcsv').disabled=!groups.length||!genes.length;
 if($('svg').disabled){$('dot').textContent=genes.length?'No matching profiles.':'Select at least one gene.';return}
 const show=$('labels').checked,col=show?115:76,step=show?55:39,left=Math.max(200,Math.min(420,Math.max(...groups.map(x=>String(x.name).length))*7+70)),w=Math.max(720,left+col*genes.length+24),h=144+step*groups.length;
 let top=0;for(let r of groups)for(let v of r.sum)top=Math.max(top,v/r.n);
 let pal=colourRamp(palette()),s='<svg xmlns="http://www.w3.org/2000/svg" width="'+w+'" height="'+h+'" viewBox="0 0 '+w+' '+h+'" style="font:12px Arial,sans-serif;fill:#163545"><rect width="100%" height="100%" fill="white"/>';
 const txt=(x,y,v,opts='')=>s+='<text x="'+x+'" y="'+y+'" '+opts+'>'+esc(v)+'</text>';
 txt(10,19,current.code+'  /  '+names[key]+'   ·   '+selection.slice(0,Math.floor((w-170)/7)),'font-weight="bold"');
 for(let i=0;i<120;i++)s+='<rect x="'+(10+i)+'" y="34" width="1.1" height="10" fill="'+pal[Math.round(i*255/119)]+'"/>';
 txt(10,59,'0');txt(130,59,val(top),'text-anchor="end"');txt(146,44,'Mean · '+current.value_scale,'font-size="11"');
 for(let i=0;i<3;i++){let p=[10,50,100][i],x=w-235+i*80;s+='<circle cx="'+x+'" cy="42" r="'+(14*Math.sqrt(p/100))+'" fill="#64848e"/>';txt(x+20,46,p+'%')}
 txt(10,89,names[key]);txt(left-7,89,'Profiles','text-anchor="end"');
 genes.forEach((g,j)=>txt(left+col*(j+.5),89,g,'text-anchor="middle" class="pick" data-gene="'+esc(g)+'" font-weight="bold"'));
 dotTable=[['dataset','filters','group_by','label','gene','n','positive','pct_positive','mean_value','positive_mean','scale']];
 groups.forEach((r,i)=>{
  let y=101+i*step;if(i%2===0)s+='<rect x="0" y="'+y+'" width="'+w+'" height="'+step+'" fill="#f3f7f7"/>';
  let long=String(r.name).length>(left-85)/7;
  s+='<g><title>'+esc(r.name)+'</title>';txt(10,y+step/2+4,r.name,long?'lengthAdjust="spacingAndGlyphs" textLength="'+(left-82)+'"':'');txt(left-7,y+step/2+4,fmt(r.n),'text-anchor="end"');s+='</g>';
  genes.forEach((g,j)=>{
   let x=left+(j+.5)*col,pct=r.p[j]/r.n,mean=r.sum[j]/r.n;
   s+='<circle cx="'+x+'" cy="'+(y+19)+'" r="'+(14*Math.sqrt(pct))+'" fill="'+pal[Math.round(255*mean/(top||1))]+'"><title>'+esc(r.name+' / '+g+' · '+(100*pct).toFixed(2)+'% · mean '+val(mean))+'</title></circle>';
   if(show)txt(x,y+47,(100*pct).toFixed(1)+'% · '+val(mean),'text-anchor="middle" font-size="10"');
   dotTable.push([current.code,selection,key,r.name,g,r.n,r.p[j],pct*100,mean,r.p[j]?r.sum[j]/r.p[j]:'',current.value_scale]);
  })
 });
 txt(10,h-14,show?'Labels give detection and mean. Area = detection. Colour = group mean on a shared linear scale.':'Area = detection. Colour = group mean on a shared linear scale.');
 vector=s+'</svg>';$('dot').innerHTML=vector;
}
const encodeRow=r=>r.map(v=>'"'+String(v).replaceAll('"','""')+'"').join(',')+'\n';
$('dotcsv').onclick=()=>download(new Blob(dotTable.map(encodeRow),{type:'text/csv'}),current.code+'_dots.csv');
$('svg').onclick=()=>download(new Blob([vector],{type:'image/svg+xml'}),current.code+'_markers.svg');
$('cells').onclick=async()=>{
 if(!md||!chosen)return;
 const s=chosen,px=X,py=Y,keys=Object.keys(md.fields),cats=md.fields,cols=columns,genes=Object.keys(markerData),arr=genes.map(g=>markerData[g][0]),code=current.code;
 let parts=[encodeRow(['dataset','view_row_1based','display_x','display_y',...keys,...genes])],lines=[];
 $('cells').disabled=true;
 try{
  for(let i=0;i<s.length;i++)if(s[i]){
   lines.push(encodeRow([code,i+1,px[i]===65535?'':px[i],py[i]===65535?'':py[i],...keys.map(k=>cats[k][cols[k]?cols[k][i]:0]),...arr.map(a=>a[i])]));
   if(lines.length===20000){parts.push(new Blob(lines));lines=[];$('cells').textContent='Exporting…';await new Promise(r=>setTimeout(r,0))}
  }
  parts.push(new Blob(lines));download(new Blob(parts,{type:'text/csv'}),code+'_values.csv');
 }finally{$('cells').disabled=false;$('cells').textContent='Save selected values'}
};

let pickGeometry=null;
function inspectPoint(e){
 if(!md||!pickGeometry||!$('load').hidden)return;
 const {active,ox,oy,scale,size}=pickGeometry,canvas=$('canvas'),box=canvas.getBoundingClientRect(),shrink=Math.min(box.width/canvas.width,box.height/canvas.height);
 const x=(e.clientX-box.left-box.width/2)/shrink+canvas.width/2,y=(e.clientY-box.top-box.height/2)/shrink+canvas.height/2;
 let chosen=-1,best=Math.max((size+2)/2,6/shrink)**2;
 for(let i=0;i<active.length;i++)if(active[i]){
  let dx=x-ox-scale*X[i],dy=y-oy+scale*Y[i],d=dx*dx+dy*dy;
  if(d<best||(d===best&&chosen>=0&&values[i]>values[chosen])){chosen=i;best=d}
 }
 if(chosen<0){$('inspect').textContent='No point nearby. Click a coloured or zero-valued point.';$('pin').hidden=true;return}
 const i=chosen,sx=box.width/2+shrink*(ox+scale*X[i]-canvas.width/2),sy=box.height/2+shrink*(oy-scale*Y[i]-canvas.height/2);
 $('pin').style.left=sx+'px';$('pin').style.top=sy+'px';$('pin').hidden=false;
 const meta=Object.entries(md.fields).map(([k,a])=>esc(names[k]||k)+' '+esc(a[columns[k]?columns[k][i]:0])).join(' &nbsp;·&nbsp; ');
 const markers=Object.entries(markerData).map(([g,[a]])=>'<span>'+esc(g)+' <b>'+val(a[i])+'</b></span>').join(' ');
 $('inspect').innerHTML='<b>View row '+fmt(i+1)+' &nbsp; / &nbsp; '+esc($('gene').value)+' '+val(values[i])+'</b><br>'+meta+'<div class="readout">'+markers+'</div><small>The nearest visible point is shown. Several profiles may overlap.</small>';
}
$('canvas').onclick=inspectPoint;
window.addEventListener('resize',()=>{$('pin').hidden=true});

let initial=datasets.find(d=>d.code===qs.get('ds'))||datasets[0];$('species').value=initial.species;populate(initial.code);change();

window.satb2Receive=satb2Receive;window.satb2Genes=satb2Genes;
}).catch(showFailure);