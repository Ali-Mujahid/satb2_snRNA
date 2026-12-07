'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const root=path.resolve(__dirname,'../analysis/synaptic_evidence_20261125');
const html=fs.readFileSync(path.join(root,'offline.html'),'utf8');
const payload=JSON.parse(html.match(/<script type="application\/json" id="sourceData">([\s\S]*?)<\/script>/)[1]);
const rows=payload.pairRoles,before=JSON.stringify(rows),settings={heatmapLayout:'full',fontsize:'13',heatmapWidth:'1120',heatmapRowHeight:'30',heatmapLimit:'',low:'#276391',high:'#ae3f28',caColor:'#187c78',inColor:'#934c89',uncertainColor:'#7f8b90',screenColor:'#9b742c',ribbonWidth:'80',arrowMode:'molecular',heatmapValues:true,heatmapKey:true,heatmapBoundary:false};
const ctx=vm.createContext({console,rows,value:id=>settings[id]??'',$:id=>({checked:settings[id]??true}),pop:s=>({CA1_Superficial:'CA1 superficial',CA1_Deep:'CA1 deep'}[s]||s.replace('IN_','IN ')),plus:n=>(n>0?'+':'')+n.toFixed(2),fmt:n=>Number(n.toPrecision(3)).toString(),esc:s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]))});
for(const name of ['pair_views.js','binding_views.js','binding_heatmap.js','binding_poster.js'])vm.runInContext(fs.readFileSync(path.join(root,'reader',name),'utf8'),ctx);
vm.runInContext(`function blend(hex,t){const ch=[1,3,5].map(p=>parseInt(hex.slice(p,p+2),16));return 'rgb('+ch.map(n=>Math.round(247+(n-247)*t)).join(',')+')';}`,ctx);
const render=()=>vm.runInContext('bindingHeatmap(rows)',ctx),base=render();
const dims=s=>s.match(/^<svg[^>]* width="([\d.]+)" height="([\d.]+)"/).slice(1).map(Number);
assert.equal((base.match(/class="binding-heatmap-row"/g)||[]).length,14);
assert.equal((base.match(/class="heatmap-rna-cell"/g)||[]).length,56);
assert.equal((base.match(/data-log2fc="[^" ]+"/g)||[]).length,28);
const groups=[...base.matchAll(/<g class="binding-heatmap-row"[^>]*data-key="([^"]+)"[^>]*data-binding="([^"]+)"[^>]*data-molecular-direction="([^"]+)"[^>]*data-synaptic-direction="([^"]+)"/g)];
for(let i=0;i<rows.length;i++){
 const p=rows[i],g=groups[i];
 assert.equal(g[1],[p.source,p.ligand,p.target,p.receptor].join('|'));assert.equal(g[2],p.binding_status);
 assert.equal(g[3],p.molecular_mode==='adhesion'?'both':p.molecular_mode==='signal'?(p.corrected_source.startsWith('CA1')?'right':'left'):'none');
 assert.equal(g[4],p.synaptic_source?(p.synaptic_source.startsWith('CA1')?'right':'left'):'none');
 for(const [gene,n] of [[p.CA1_gene,p.CA1_log2FC],[p.IN_gene,p.IN_log2FC]])assert(base.includes('data-gene="'+gene+'" data-log2fc="'+n+'"'));
}
assert.equal(groups.filter(g=>g[4]!=='none').length,2,'Only the reciprocal NRXN1–NLGN1 rows have an assigned synaptic prediction');
assert.equal(groups.filter(g=>g[2]==='unverified'&&g[3]==='none').length,2);
assert.equal(groups.filter(g=>g[2]==='indirect'&&g[3]==='none').length,1);
assert.equal((base.match(/class="heatmap-compartment-key"/g)||[]).length,new Set(rows.flatMap(p=>[p.CA1_gene,p.IN_gene])).size);
for(const g of new Set(rows.flatMap(p=>[p.CA1_gene,p.IN_gene]))){ctx.g=g;const s=vm.runInContext('shortLocations[g]',ctx);assert(s&&base.includes('data-gene="'+g+'"'));}
const visibleText=base.replace(/<[^>]+>/g,' ').replace(/\s+/g,' ');
assert(visibleText.includes('phosphacan')&&visibleText.includes('cleavage matters')&&visibleText.includes('SLIT-C')&&visibleText.includes('pre/post unresolved'));
assert(base.includes('not an endpoint in this row')&&base.includes('same proposed excitatory orientation'));
const legacy=vm.runInContext('bindingFigure(rows)',ctx);
assert(dims(base)[0]*dims(base)[1]<dims(legacy)[0]*dims(legacy)[1]*.6,'Default compact figure reduces total area by at least 40%, retaining all 14 rows and locations');
const variants={default:base};
for(const mode of ['resource','synaptic']){settings.arrowMode=mode;assert.equal(render(),base,'Both direction columns are independent of the legacy arrow-mode control');}
for(const width of ['820','1120','1600'])for(const font of ['12','13','18']){
 Object.assign(settings,{heatmapWidth:width,fontsize:font});const s=render();
 assert(!/(?:NaN|undefined|Infinity)/.test(s));assert.equal((s.match(/class="binding-heatmap-row"/g)||[]).length,14);assert(s.includes('font-size="'+font+'"'));
 if(width==='820'&&font==='18')variants.large_text=s;
 if(width==='820'&&font==='13')variants.narrow=s;
}
Object.assign(settings,{fontsize:'13',heatmapWidth:'1120',low:'#123456',high:'#654321',heatmapBoundary:true,heatmapLimit:'.5'});
variants.styled=render();assert(variants.styled.includes('−0.5 to +0.5'));
settings.heatmapKey=false;const noKey=render();assert(!noKey.includes('class="heatmap-compartment-key"'));assert(dims(noKey)[1]<dims(base)[1]);
ctx.rows=[];assert(render().includes('No rows match'));
ctx.rows=rows;assert.equal(JSON.stringify(rows),before,'Heatmap settings never change saved RNA/evidence values');
Object.assign(settings,{heatmapLayout:'poster',heatmapRoles:true,heatmapWidth:'600',heatmapRowHeight:'24',fontsize:'13',heatmapDotSize:'7',heatmapStyle:'tile',heatmapValues:false,heatmapBoundary:false,heatmapLimit:'',low:'#276391',high:'#ae3f28'});
const poster=render();variants.poster_heatmap=poster;
assert(dims(poster)[0]*dims(poster)[1]<dims(base)[0]*dims(base)[1]*.4,'Poster area must be less than 40% of the previous compact figure');
assert.equal((poster.match(/class="heatmap-rna-cell"/g)||[]).length,56);
assert(!poster.includes('heatmap-compartment-key')&&!poster.includes('Pre → post')&&!poster.includes('CA1 loc.'),'No right-hand annotation columns in poster layout');
assert(poster.includes('SST parent')&&!poster.includes('C6.0'));
const expectedRoles=[['?','R'],['A','A'],['L','R'],['L','R'],['L','R'],['L','R'],['R','L'],['R','L'],['T','L'],['A','A'],['R','L'],['R','L'],['R','L'],['R','L']];
for(let i=0;i<rows.length;i++){
 ctx.roleRow=rows[i];
 assert.deepEqual(['CA1','IN'].map(side=>vm.runInContext('posterProteinRole(roleRow,"'+side+'")',ctx)),expectedRoles[i]);
}
assert(poster.includes('L ligand')&&poster.includes('A adhesion partner')&&poster.includes('U / I do not establish direct'));
settings.heatmapRoles=false;const noRoles=render();assert(!noRoles.includes('L ligand'));settings.heatmapRoles=true;
for(const mode of ['tile','dot']){
 settings.heatmapStyle=mode;const output=render();
 assert.equal((output.match(/class="binding-heatmap-row poster-binding-row"/g)||[]).length,14);
 const pg=[...output.matchAll(/data-key="([^"]+)" data-binding="([^"]+)" data-molecular-direction="([^"]+)"/g)];
 for(let i=0;i<rows.length;i++){
   const p=rows[i];assert.equal(pg[i][1],groups[i][1]);assert.equal(pg[i][2],groups[i][2]);assert.equal(pg[i][3],groups[i][3]);
   for(const [gene,n] of [[p.CA1_gene,p.CA1_log2FC],[p.IN_gene,p.IN_log2FC]])assert(output.includes('data-gene="'+gene+'" data-log2fc="'+n+'"'));
 }
 assert(output.includes('not synaptic flow')&&output.includes('U unverified binding'));
 if(mode==='dot'){
   variants.poster_dotplot=output;
   const circles=[...output.matchAll(/class="poster-rna-dot" data-log2fc="([^"]+)"[^>]+r="([^"]+)"/g)];
   assert.equal(circles.length,28);
   const lim=Math.max(...rows.flatMap(p=>[Math.abs(p.CA1_log2FC),Math.abs(p.IN_log2FC)]));
   for(const c of circles)assert(Math.abs(Number(c[2])**2-49*Math.abs(Number(c[1]))/lim)<1e-8,'Dot area must scale with absolute log2FC');
   settings.heatmapLimit='.2';const limited=render();
   assert.deepEqual([...limited.matchAll(/class="poster-rna-dot"[^>]+r="([^"]+)"/g)].map(m=>m[1]),circles.map(m=>m[2]),'Color limits must not change dot area');settings.heatmapLimit='';
 }
}
for(const width of ['460','600','900'])for(const font of ['12','13','18'])for(const vals of [false,true]){
 Object.assign(settings,{heatmapWidth:width,fontsize:font,heatmapValues:vals});const out=render();assert(!/(?:NaN|undefined|Infinity)/.test(out));
 if(width==='460'&&font==='18'&&!vals)variants.poster_large_text=out;
}
ctx.rows=[];assert(render().includes('No rows match'));
ctx.rows=rows;assert.equal(JSON.stringify(rows),before);
assert(html.includes('data-view="binding-heatmap"')&&html.includes('function bindingHeatmap(rows)'),'New tab and renderer are in the standalone publication');
assert(!html.includes('<script src="binding_heatmap.js"'),'Offline explorer must be self-contained');
if(process.env.SYNAPTIC_QA_DIR){fs.mkdirSync(process.env.SYNAPTIC_QA_DIR,{recursive:true});for(const [k,s] of Object.entries(variants))fs.writeFileSync(path.join(process.env.SYNAPTIC_QA_DIR,'heatmap_'+k+'.svg'),s);}
console.log(JSON.stringify({status:'PASS',source_rows:rows.length,poster_px:dims(poster),compact_px:dims(base),legacy_px:dims(legacy),checks:'All genes/signs/raw fold changes, 14 rows, molecular directions, evidence tiers, full audit retained, poster heatmap/dotplot, area proportional to absolute fold change, source immutability, size controls and empty filters'}));
