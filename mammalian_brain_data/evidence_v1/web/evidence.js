const EV=(()=>{
'use strict';
const src='__EVROOT__',cat=__CATALOG__,names={evidence:'Overview',cellmaps:'Focused UMAPs',boxplots:'Boxplots',markers:'Marker dots',structure:'3D genome',loops:'Loops & aggregates',repeats:'TE landscapes',reports:'Reports & downloads'};
const docs=['SATB2_beyond_pyramidal_cells.pdf','SATB2_contact_and_TE_atlas.pdf'],ref='https://github.com/Ali-Mujahid/satb2_snRNA/tree/main/mammalian_brain_data/evidence_v1';
const btnF=(f,title)=>`<button class="quiet" data-file="${esc(f)}">↓ ${esc(title||f.split('/').pop())}</button>`;
const tfile=k=>'tables/'+cat.tables.find(t=>t.split('.')[0]===k),dl=(...keys)=>keys.map(k=>btnF(tfile(k),k.replaceAll('_',' '))).join(' ');
const label=(k,id)=>`<label>${k}<select id="${id}"></select></label>`,unique=(a,key)=>[...new Set(a.map(r=>r[key]))],num=x=>x==null||x===''||x==='NA'?null:Number(x),f=x=>fmt(num(x));
const controls=(...s)=>'<div class="selects evct">'+s.join('')+'</div>',note=t=>'<p class="note">'+t+'</p>',head=(k,title)=>`<small>${k}</small><h2>${title}</h2>`;
const clip=(x,l,h)=>Math.max(l,Math.min(x,h)),pal=['#eaf4f5','#52a8a2','#114564'],color=(scale,k)=>'rgb('+ramp(scale,k).join(',')+')';
const card=s=>'<article class="card">'+s+'</article>',pair=(a,b)=>'<div class="two">'+card(a)+card(b)+'</div>',area=id=>`<div class="scroller" id="${id}"></div>`;
const reportBtns=()=>controls(btnF(docs[0],'Evidence report · 21 pages'),btnF(docs[1],'Contact & TE atlas · 78 pages'),btnF('tablesZip','134 tables · ZIP'),btnF('figuresZip','15 figures · ZIP'));
const svg=(w,h,s)=>`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" font-family="Arial,sans-serif" font-size="13" fill="#16394b"><rect width="100%" height="100%" fill="white"/>${s}</svg>`;
const txt=(x,y,s,a='start',size=13,c='#16394b')=>`<text x="${x}" y="${y}" fill="${c}" font-size="${size}" text-anchor="${a}">${esc(s)}</text>`;
const line=(x,y,u,v,c='#dce6ea',w=1)=>`<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${c}" stroke-width="${w}"/>`;
const tip=t=>'<title>'+esc(t)+'</title>',rect=(x,y,w,h,c,t='')=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${c}">${t?tip(t):''}</rect>`,circle=(x,y,r,c,t)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}">${tip(t)}</circle>`;
function tocsv(rows,n){if(!rows.length)return;const h=Object.keys(rows[0]);csv([h,...rows.map(r=>h.map(k=>r[k]))],n)}
const vector=(id,name)=>save(new Blob([$(id).querySelector('svg').outerHTML],{type:'image/svg+xml'}),name+'.svg');
const tools=(id='chart')=>`<button class="quiet" id="${id}svg">↓ SVG</button><button id="${id}csv">↓ CSV</button>`;
function plot(id,markup,rows,name){html(id,markup);$(id+'svg').onclick=()=>vector(id,name);$(id+'csv').onclick=()=>tocsv(rows,name)}
function grid(id,rows,keys,limit=250){table(id,keys.map(k=>k.replaceAll('_',' ')),rows.slice(0,limit).map(r=>keys.map(k=>r[k]==='NA'?'–':/^-?\d+\.\d+(e[+-]?\d+)?$/i.test(r[k])?f(r[k]):r[k])))}
let epoch=0;
const sha=async v=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',v)),n=>n.toString(16).padStart(2,'0')).join('');
async function fetchFile(k){
 if(!cat.files[k])throw Error('Missing file '+k);
 for(let i=0;i<3;i++)try{
 const r=await fetch(src+k+(i?'?retry='+i:''),{signal:AbortSignal.timeout(90000)});
 if(!r.ok)throw Error(k+' · HTTP '+r.status);
 const v=await r.arrayBuffer();if(await sha(v)!==cat.files[k][0])throw Error('Integrity check failed for '+k);
 return v
 }catch(e){if(i===2)throw e;await new Promise(r=>setTimeout(r,700))}
}
async function group(m){const b=new Blob(await Promise.all(m.parts.map(fetchFile)));if(b.size!==m.n||await sha(await b.arrayBuffer())!==m.hash)throw Error('Download check failed.');return b}
const cache=new Map();
async function read(k){
 if(cache.has(k))return cache.get(k);
 const run=async()=>{let file=tfile(k),b=await fetchFile(file);
 let s=file.endsWith('.gz')?await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).text():new TextDecoder().decode(b);
 let [h,...rows]=s.trimEnd().split(/\r?\n/);const keys=h.split('\t');
 return rows.map(t=>{const a=t.split('\t'),o={};keys.forEach((key,i)=>o[key]=a[i]);return o})};
 let p=run();cache.set(k,p);if(cache.size>22)cache.delete(cache.keys().next().value);
 try{return await p}catch(e){cache.delete(k);throw e}
}
const readall=(...keys)=>Promise.all(keys.map(read));
document.addEventListener('click',async e=>{const t=e.target.closest('[data-file]');if(!t)return;
 const key=t.dataset.file,title=t.textContent;t.disabled=true;t.textContent='Verifying…';
 try{if(key.endsWith('Zip'))save(await group(cat[key]),'SATB2_evidence_'+key.slice(0,-3)+'.zip');
 else save(new Blob([await fetchFile(key)],{type:mime(key)}),key.split('/').pop())}catch(e){fail(e)}finally{t.textContent=title;t.disabled=false}
});
const pages=()=>({evidence:overview,cellmaps:maps,boxplots:boxes,markers:dots,structure:structure,loops:loops,repeats:repeats,reports:reports});
function route(key){
 const serial=++epoch;
 html('ev',`<div class="evnav">${Object.entries(names).map(([k,v])=>`<a href="#${k}" ${k===key?'aria-current="page"':''}>${v}</a>`).join('')}</div><div id="evbody"><p role="status">Reading verified data…</p></div>`);
 pages()[key](()=>serial===epoch&&active==='evidence').catch(e=>{if(serial===epoch)fail(e)});
}
async function overview(current){
 const a=await read('START_cell_evidence');if(!current())return;
 html('evbody',card(head('Evidence report   /   14 December 2026','Where is SATB2 detected beyond pyramidal cells?')+
 '<p class="lead">Two mouse hypothalamic populations show reproducible enrichment. Human pontine neurons and prefrontal astrocytes merit follow-up. The evidence varies across mammals, and the same cell types have rarely been measured with all assays.</p>'+reportBtns())+
 '<div class="evstats">'+[['boxplots','40 mice','Paired hypothalamic contrasts'],['cellmaps','5,275 nuclei','SATB2-positive PFC astrocyte profiles'],['structure','78 maps','Motor cortex contacts and insulation'],['repeats','12 assemblies','Native repeat annotations']].map(([key,title,body])=>`<a href="#${key}"><strong>${title}</strong>${body} ↗</a>`).join('')+'</div>'+
 card(head('Interpretation','Evidence by cell population')+area('egrade')+note('Numbers in brackets refer to the evidence report. The human astrocyte screen compares RNA-positive with RNA-zero nuclei within donors. Neither repeat overlap nor a contact establishes protein production or enhancer function.')+controls(dl('START_cell_evidence','START_index','core_sources','RNA_coverage'),`<a href="${ref}" target="_blank" rel="noopener">Methods and table keys ↗</a>`))+
 pair(head('Cell identity','Inspect the RNA signal')+'<p>Locate hypothalamic clusters 23-2 and 59, inspect pontine clusters 374 and 381, or highlight astrocytes with paired RNA and accessible peaks.</p>'+controls('<a href="#cellmaps">Focused maps</a><a href="#markers">Marker dots</a><a href="#boxplots">Donor comparisons</a><a href="#tests">Age & disease</a>'),head('Sequence context','Inspect the locus')+'<p>Compare the promoter with local insulation minima, compartment polarity, contact peaks and repeat fragments in the same assembly.</p>'+controls('<a href="#structure">Contact maps</a><a href="#loops">Loops</a><a href="#repeats">Repeat explorer</a><a href="#reports">All files</a>')));
 grid('egrade',a,['population','assessment','evidence']);
}
async function reports(current){
 const idx=await read('START_index');if(!current())return;
 html('evbody',card(head('Library','Reports, figures and source tables')+reportBtns()+controls(btnF('README.md','Methods & keys'),btnF('atlas_references.txt','References'),`<a href="${ref}" target="_blank" rel="noopener">Browse repository ↗</a>`)+`<details><summary>Evidence report contents</summary>${area('reportIndex')}</details>`)+
 '<div class="evlibrary">'+card(head('Public data','Search 134 tables')+'<input type="search" id="efiletext" placeholder="e.g. insulation, donor, TE, age" aria-label="Filter tables"><p id="fileN" class="note"></p><div id="fileList"></div>')+
 card(head('Report figures','Figure preview')+controls(label('Select a plot','efig'),'<span id="efiles"></span>')+'<div id="epreview"></div>'+note('Click the preview to enlarge. Rasterised points in the SVG preserve the source embeddings. The earlier <a href="#figures">manuscript figures</a> and <a href="#sources">original data</a> remain available.'))+'</div>');
 grid('reportIndex',idx,Object.keys(idx[0]));
 const list=()=>{const a=cat.tables.filter(k=>val('efiletext').toLowerCase().split(/\s+/).every(t=>k.toLowerCase().includes(t)));
 html('fileN',a.length+' of '+cat.tables.length+' files · .gz files are gzip compressed');
 html('fileList',a.map(k=>`<button class="bare" data-file="tables/${k}">${k} <span>↓ ${fmt(Math.ceil(cat.files['tables/'+k][1]/1024))} KB</span></button>`).join(''))};
 $('efiletext').oninput=list;list();
 options('efig',cat.figures.map(s=>[s,s.replaceAll('_',' ')]));
 let seq=0;
 const figure=async()=>{const k='figures/'+val('efig'),n=++seq;html('efiles',btnF(k+'.png','PNG')+' '+btnF(k+'.svg','SVG'));html('epreview','Loading…');
 const b=await fetchFile(k+'.png');if(n!==seq||!current())return;
 const img=new Image(),url=URL.createObjectURL(new Blob([b],{type:'image/png'}));img.alt=k;img.src=url;img.onload=()=>URL.revokeObjectURL(url);img.onclick=()=>img.classList.toggle('zoomed');$('epreview').replaceChildren(img)};
 $('efig').onchange=()=>figure().catch(fail);await figure()
}
