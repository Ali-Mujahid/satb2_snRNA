const prefix='https://raw.githubusercontent.com/Ali-Mujahid/satb2_snRNA/main/CA1-proposal/downloads/';
$('downloads').innerHTML=Object.entries({'Offline.zip':'Offline viewer','Tables.zip':'All tables','AnnData.zip':'Scanpy · AnnData','SVGs.zip':'Original SVGs','Figures.pdf':'Figure book','Original_report.zip':'Original report'}).map(([k,v])=>'<a href="'+prefix+k+'">'+v+'</a>').join('')+'<a href="https://github.com/Ali-Mujahid/satb2_snRNA/tree/main/CA1-proposal">Code and source notes</a>';
const ranges=[['width','Width · px',760,2100,20,1140],['height','Height · px',440,1450,10,660],['expand','Radial height · %',60,270,5,115],['radius','Dot radius · px',.4,11,.2,3.8],['opacity','Dot opacity · %',10,100,5,90],['font','Font · px',11,22,1,16]];
const radius={umap:1.6,scatter:1.8,laminar:2.2,agreement:3.4,dot:5,map:4},saved={},defaults={dot:'Satb2, Calb1, St18, Ndst4, Col11a1, Sox5',interactions:'Ptn, St18, Grid2, Calb1, Ndst4, Col11a1, Sox5',components:'Ptn, St18, Grid2'};
$('sliders').innerHTML=ranges.map(([k,a,min,max,step,v])=>'<label id="lab'+k+'"><output id="out'+k+'"></output>'+a+'<input type="range" id="'+k+'" min="'+min+'" max="'+max+'" step="'+step+'" value="'+v+'"></label>').join('')+'<label id="laywide" class="check"><input type="checkbox" id="wide">Full width per section</label>';
$('colors').innerHTML=Object.entries(palette).map(([id,[label,color]])=>'<label>'+label+'<input type="color" id="c'+id+'" value="'+color+'"></label>').join('');
$('tabs').innerHTML=Object.entries(views).map(([k,name])=>'<button id="nav'+k+'">'+name+'</button>').join('');
$('quick').innerHTML=['St18','Satb2','Calb1','Ndst4','Col11a1','Sox5','Grid2','Ptn','Lrmp','Trib2','Peg10'].map(k=>'<button data-g="'+k+'">'+k+'</button>').join('');
$('sections').innerHTML=sections.map((s,i)=>'<label id="choose'+i+'">'+donor(i)+'<select id="section'+i+'">'+s.map((k,b)=>'<option '+(b===Math.floor(s.length/2)?'selected':'')+' value="'+k+'">Section '+k+' · '+D.cells[i].filter(r=>r[0]===k).length+' cells</option>').join('')+'</select></label>').join('');
const opt=document.querySelectorAll('aside input, aside select'),init=Array.from(opt).map(u=>[u,u.value,u.checked]);
const set=(key,s)=>$(key).textContent=s;
function table(){
 const a=last.rows;
 $('table').innerHTML=a.length?'<p class="hint">'+(a.length-1)+' rows · first 100 shown. Download Plot data for the full selection.</p><table>'+a.slice(0,101).map((r,b)=>'<tr>'+r.map(k=>'<'+(b?'td':'th')+'>'+esc(k==null?'NA':typeof k==='number'&&!Number.isInteger(k)?+k.toPrecision(6):k)+'</'+(b?'td':'th')+'>').join('')+'</tr>').join('')+'</table>':'No data.';
}
$('table').parentElement.ontoggle=()=>{if($('table').parentElement.open)table()};
function render(){
 ranges.forEach(([k])=>set('out'+k,v(k)));
 $('canvas').classList.toggle('actual',!on('fit'));$('labexpand').hidden=mode!=='map'||v('maptype')==='real';$('laywide').hidden=mode!=='map';
 sections.forEach((s,i)=>$('choose'+i).hidden=on('allsections')||!donors().includes(i));
 document.querySelectorAll('#quick button').forEach(b=>b.classList.toggle('on',b.dataset.g===gene));
 const count=D.stats.filter(d=>d[gene]).length;
 set('idinfo',(D.ids[gene]||gene)+' · '+count+'/4 WT panels'+(D.genes[gene]?.[16]?' · P60 pairs':'')+(defaults[mode]?' · Use + Selected to edit the gene list.':''));
 set('testinfo',notes[v('test')]||'Choose an analysis to annotate this figure.');
 $('threshold').disabled=!v('test');
 $('cap').parentElement.hidden=!['map','umap','laminar'].includes(mode)&&!(mode==='dot'&&v('dotmetric')==='mean');
 last=figure(mode,v('test'));
 $('canvas').innerHTML=last.svg;$('summary').innerHTML=last.metrics.map(([k,s])=>'<div><strong>'+esc(k)+'</strong><small>'+esc(s)+'</small></div>').join('');
 set('heading',last.heading);set('caption',last.caption);set('notice',last.warning);$('notice').hidden=!last.warning;$('refs').innerHTML=last.links;
 $('tsv').disabled=last.rows.length<2;
 if($('table').parentElement.open)table();
}
function choose(k,first=false){
 if(!Object.hasOwn(views,k))k='map';
 if(!first)saved[mode]={radius:v('radius'),test:v('test'),title:v('title'),panel:v('panel'),height:v('height')};
 mode=k;
 const options=testOptions[k]||[];
 $('test').innerHTML='<option value="">Off</option>'+options.map((s,i)=>i%2?'':'<option value="'+s+'">'+options[i+1]+'</option>').join('');
 for(const [id,t] of Object.entries({test:k==='scatter'?'frozen':k==='interactions'?'paired':'',radius:radius[k]||5,title:'',panel:defaults[k]||'',height:k==='scatter'||k==='agreement'?800:660,...saved[k]}))$(id).value=t;
 document.querySelectorAll('[data-for]').forEach(x=>x.hidden=!x.dataset.for.split(' ').includes(k));
 document.querySelector('.geneBlock').hidden=['ish','laminar'].includes(k);
 $('viewControls').hidden=['ish','laminar'].includes(k);
 $('cap').parentElement.hidden=!['map','dot','umap','laminar'].includes(k);
 if(k==='laminar')$('viewControls').hidden=false;
 $('cap').parentElement.hidden=!['map','umap','laminar'].includes(k)&&!(k==='dot'&&v('dotmetric')==='mean');
 Object.keys(views).forEach(id=>{$('nav'+id).classList.toggle('on',id===k);$('nav'+id).setAttribute('aria-pressed',String(id===k))});
 render()
}
function apply(name){
 const found=getName(name);
 if(!found){set('badgene','Unknown symbol. Select a match from the list.');return}
 set('badgene','');gene=found;$('gene').value=gene;
 if(['scatter','agreement'].includes(mode))$('labels').value=unique([gene,...parse(v('labels'))]).slice(0,14).join(', ');
 render()
}
let timeout;
opt.forEach(o=>{
 if(o.id==='gene')return;
 o.addEventListener('input',()=>{clearTimeout(timeout);timeout=setTimeout(render,['text','color'].includes(o.type)?150:45)});
 o.addEventListener('change',()=>{clearTimeout(timeout);render()})
});
$('gene').oninput=()=>{
 const q=v('gene').trim().toLowerCase();
 $('genes').innerHTML=names.filter(g=>g.toLowerCase().startsWith(q)||D.ids[g].toLowerCase().startsWith(q)).slice(0,60).map(k=>'<option value="'+esc(k)+'">'+esc(D.ids[k])+'</option>').join('');
 if(getName(q))apply(q)
};
$('gene').onkeydown=e=>{if(e.key==='Enter')apply(v('gene'))};$('apply').onclick=()=>apply(v('gene'));
document.querySelectorAll('#quick button').forEach(b=>b.onclick=()=>apply(b.dataset.g));
for(const k of Object.keys(views))$('nav'+k).onclick=()=>{choose(k);try{history.replaceState(null,'','#'+k)}catch{}};
$('resetColors').onclick=()=>{for(const [k,[,value]] of Object.entries(palette))$('c'+k).value=value;render()};
$('restore').onclick=()=>{init.forEach(([o,t,b])=>{o.value=t;if(o.type==='checkbox')o.checked=b});gene='St18';set('badgene','');Object.keys(saved).forEach(k=>delete saved[k]);choose(mode,true)};
$('addGene').onclick=()=>{const p=parse(v('panel'));if(p.length>=14&&!p.includes(gene)){set('badgene','Remove one gene before adding another.');return}$('panel').value=unique([...p,gene]).join(', ');render()};
$('removeGene').onclick=()=>{$('panel').value=parse(v('panel')).filter(g=>g!==gene).join(', ');render()};
$('setDefault').onclick=()=>{$('panel').value=defaults[mode];render()};$('read').onclick=()=>{$('methods').open=true};
function save(blob,file){
 const url=URL.createObjectURL(blob),el=document.createElement('a');el.href=url;el.download=file;
 document.body.append(el);el.click();el.remove();setTimeout(()=>URL.revokeObjectURL(url),40000)
}
const svgBlob=()=>new Blob([last.svg],{type:'image/svg+xml;charset=utf-8'}),file=()=>('CA1-'+mode+'-'+gene).replace(/[^\w.-]/g,'_');
$('svg').onclick=()=>{render();save(svgBlob(),file()+'.svg')};
$('tsv').onclick=()=>{render();save(new Blob([last.rows.map(r=>r.map(k=>k==null?'NA':String(k).replace(/[\t\r\n]/g,' ')).join('\t')).join('\n')+'\n'],{type:'text/tab-separated-values'}),file()+'.tsv')};
$('png').onclick=()=>{
 render();const url=URL.createObjectURL(svgBlob()),im=new Image(),name=file();
 im.onload=()=>{
  const canvas=document.createElement('canvas'),s=Math.min(4,Math.sqrt(4.5e7/(im.width*im.height)),16000/im.height);
  canvas.width=Math.round(im.width*s);canvas.height=Math.round(im.height*s);
  canvas.getContext('2d').drawImage(im,0,0,canvas.width,canvas.height);URL.revokeObjectURL(url);
  canvas.toBlob(b=>{if(b)save(b,name+'.png');else alert('Please use SVG or reduce the image size.')},'image/png');
 };
 im.src=url
};
$('batch').onclick=async()=>{
 const b=$('batch'),old=b.textContent;b.disabled=true;b.textContent='Preparing…';
 await new Promise(resolve=>setTimeout(resolve,30));
 const files={},prev=mode;
 try{
  for(const k of Object.keys(views)){
   if(k!==mode)choose(k);
   files[file()+'.svg']=fflate.strToU8(last.svg);
   files[file()+'.txt']=fflate.strToU8(last.heading+'\n'+last.warning+'\n'+last.caption);
  }
  save(new Blob([fflate.zipSync(files,{level:5})],{type:'application/zip'}),'CA1-'+gene+'-figures.zip');
 }finally{choose(prev);b.disabled=false;b.textContent=old}
};
choose(location.hash.slice(1),true);

