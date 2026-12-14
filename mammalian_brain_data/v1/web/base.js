"use strict";
const $=id=>document.getElementById(id);
const esc=v=>String(v??'').replace(/[<>&"']/g,k=>({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&#39;'}[k]));
const plain=x=>x==null?'–':typeof x==='number'?fmt(x):String(x),fmt=x=>x==null||!Number.isFinite(x)?'–':Number.isInteger(x)?x.toLocaleString('en-US'):Math.abs(x)<.001?x.toExponential(2):x.toLocaleString('en-US',{maximumSignificantDigits:5}),count=x=>x.toLocaleString('en-US'),pct=x=>x==null||!isFinite(x)?'–':x>0&&x<.01?'<0.01%':x.toFixed(2)+'%';
const capital=t=>t[0].toUpperCase()+t.slice(1).replaceAll('_',' '),speciesName=t=>({'macaque':'Macaque','cow':'Cattle','sugarglider':'Sugar glider','pig-tailed-macaque':'Pig-tailed macaque','bat':'Pale spear-nosed bat','mouse lemur':'Mouse lemur'}[t]||capital(t));
const nice=k=>({'develop':'Developing brain · ANTIPODE','SVZ':'Pig-tailed macaque · fetal SVZ','LGN':'Macaque · lateral geniculate nucleus','EAE':'Marmoset · EAE and controls','M1':'Motor cortex · four species','Multiome':'Cortical multiome · four species','ACC':'Primate anterior cingulate · scores','lineage':'Interneuron development · eight mammals','striatum':'Striatum · seven species','amygdala_rat':'Rat amygdala · cocaine exposure','lemur_brain':'Mouse lemur · cortex and brainstem','lemur_axis':'Mouse lemur · mixed hypothalamus–pituitary','sheep_Pre':'Sheep cortex · before processing','sheep_Post':'Sheep cortex · after processing'}[k]|| (k.startsWith('PFC_')?'Prefrontal cortex · '+speciesName(k.slice(4)):k.startsWith('aging_')?'Rhesus age · '+k.slice(6).replace('glutamergic','glutamatergic'):k.startsWith('lineage_')?'Interneuron development · '+speciesName(k.slice(8).replace('opposum','opossum')):k.startsWith('signed_')?'Inhibitory scores · '+k.slice(7):k));
const options=(id,arr,select)=>{let el=$(id);el.replaceChildren(...arr.map(t=>Array.isArray(t)?new Option(t[1],t[0]):new Option(t,t)));if(select!==undefined&&[...el.options].some(o=>o.value===select))el.value=select};
const val=id=>$(id).value,show=(id,yes)=>$(id).hidden=!yes,html=(id,s)=>$(id).innerHTML=s;
const btn=(name,label,cls='quiet')=>'<button class="'+cls+'" data-dl="'+esc(name)+'">'+esc(label)+'</button>';
const help='https://github.com/Ali-Mujahid/satb2_snRNA/tree/main/mammalian_brain_data/v1';
document.querySelectorAll('.methodlink').forEach(x=>x.href=help+'#readme');
function fail(e){console.error(e);$('warn').textContent='Loading failed. '+e.message+' Please retry or use the download links.';show('warn',true)}
function save(blob,name){const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),30000)}
function csv(rows,name){const encode=v=>'"'+String(v??'').replaceAll('"','""')+'"';save(new Blob([rows.map(r=>r.map(encode).join(',')).join('\r\n')],{type:'text/csv;charset=utf-8'}),name+'.csv')}
const memo=new Map;
async function resource(k,cache=true){
 if(!ASSETS[k])throw Error('Missing file '+k);
 if(memo.has(k))return memo.get(k);
 const run=async()=>{
  for(let i=0;i<3;i++)try{
   const r=await fetch(ROOT+k+(i?'?retry='+i:''),{signal:AbortSignal.timeout(60000)});if(!r.ok)throw Error('HTTP '+r.status+' for '+k);
   const v=new Uint8Array(await r.arrayBuffer()),d=new Uint8Array(await crypto.subtle.digest('SHA-256',v));
   if(Array.from(d,j=>j.toString(16).padStart(2,'0')).join('')!==ASSETS[k])throw Error('File check failed for '+k);
   return v
  }catch(e){if(i===2)throw e;await new Promise(r=>setTimeout(r,600*(i+1)))}
 };const p=run();if(cache){memo.set(k,p);while(memo.size>12)memo.delete(memo.keys().next().value)}
 try{return await p}catch(e){memo.delete(k);throw e}
}
const unzip=parts=>new Response(new Blob(parts).stream().pipeThrough(new DecompressionStream('deflate')));
const unpack=async k=>unzip([await resource(k)]).json();
const mime=k=>({'pdf':'application/pdf','svg':'image/svg+xml','png':'image/png','tsv':'text/tab-separated-values','zip':'application/zip'}[k.split('.').pop()]||'application/octet-stream');
async function download(el){let k=el.dataset.dl,label=el.textContent;el.disabled=true;el.textContent='Checking file…';try{save(new Blob([await resource(k,false)],{type:mime(k)}),k.split('/').pop())}catch(e){fail(e)}finally{el.textContent=label;el.disabled=false}}
document.addEventListener('click',e=>{let b=e.target.closest('[data-dl]');if(b)download(b);let p=e.target.closest('[data-page]');if(p){if(location.hash==='#'+p.dataset.page)route();else location.hash=p.dataset.page}});
const coloring=['#267b94','#cb562a','#7860a8','#398461','#b44970','#bc841c','#585991','#479895','#bf5c4c','#5c8eaa','#92467d','#64834c','#887043'];
function table(id,head,rows,render=null){
 let hd=head.map(c=>'<th scope="col">'+esc(c)+'</th>').join('');
 html(id,'<table><thead><tr>'+hd+'</tr></thead><tbody>'+rows.map((r,i)=>'<tr>'+r.map((v,j)=>render?render(v,i,j):'<td>'+esc(plain(v))+'</td>').join('')+'</tr>').join('')+'</tbody></table>')
}
let data,T,genes,views,active,initialized=false;
const tabs={umap:'UMAPs',dots:'Marker dot plots',chromatin:'Accessibility & Hi-C',tests:'Age & disease tests',figures:'Figures',sources:'Data & sources'};
function route(){
 const page=location.hash.slice(1);active=Object.hasOwn(tabs,page)?page:'umap';
 document.querySelectorAll('#tabs button').forEach(b=>b.toggleAttribute('aria-current',b.dataset.page===active));
 show('rna',['umap','dots'].includes(active));show('mapPane',active==='umap');show('dotsPane',active==='dots');
 for(const k of ['chromatin','figures','sources','tests'])show(k==='chromatin'?'signals':k,k===active);
 if(['umap','dots'].includes(active))refresh();
 if(active==='chromatin')signals();
 if(active==='figures')loadFigure(figKey);
 if(active==='tests')tests();
 if(active==='sources')sourcePage();
}
async function start(){
 data=await unpack('results.bin');T=data.tables;genes=data.genes;views=data.rna;
 html('tabs',Object.entries(tabs).map(([k,t])=>'<button data-page="'+k+'">'+t+'</button>').join(''));
 setupRNA();setupSignals();setupOther();initialized=true;window.addEventListener('hashchange',route);route();
}
