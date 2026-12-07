'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const root=path.resolve(__dirname,'../analysis/synaptic_evidence_20261125'),html=fs.readFileSync(path.join(root,'offline.html'),'utf8');
const rows=JSON.parse(html.match(/<script type="application\/json" id="sourceData">([\s\S]*?)<\/script>/)[1]).pairRoles,before=JSON.stringify(rows);
const settings={fontsize:'13',sourceDotSource:'IN_C6',sourceDotFullCaption:true,sourceDotWires:true,sourceWireColor:'#187c78',sourceWireWidth:'1.8',sourceDotWidth:'480',sourceDotRowHeight:'27',sourceDotRadius:'5.5',sourceDotMetric:'CA1',sourceDotGrid:true,sourceDotBackground:true,networkWidth:'760',networkRowHeight:'27',networkLineWidth:'1.25',networkOpacity:'65',networkLinkColor:'#55636a',low:'#276391',high:'#ae3f28',rankColor:'#b32243',exampleLimit:'',uncertainColor:'#7f8b90',screenColor:'#9b742c'};
const ctx=vm.createContext({rows,console,value:id=>settings[id]??'',$:id=>({checked:settings[id]??false}),pop:s=>({CA1_Superficial:'CA1 superficial',CA1_Deep:'CA1 deep'}[s]||s.replace('IN_','IN ')),plus:n=>(n>0?'+':'')+n.toFixed(2),fmt:n=>Number(n.toPrecision(3)).toString(),esc:s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]))});
for(const name of ['pair_views.js','binding_views.js','binding_heatmap.js','pair_example_views.js'])vm.runInContext(fs.readFileSync(path.join(root,'reader',name),'utf8'),ctx);
vm.runInContext(`function blend(hex,t){const ch=[1,3,5].map(p=>parseInt(hex.slice(p,p+2),16));return 'rgb('+ch.map(n=>Math.round(247+(n-247)*t)).join(',')+')';}`,ctx);
const dot=()=>vm.runInContext('sourceTargetDotFigure(rows)',ctx),network=()=>vm.runInContext('bipartitePairFigure(rows)',ctx),d=dot(),n=network();
const dims=s=>s.match(/^<svg[^>]* width="([\d.]+)" height="([\d.]+)"/).slice(1).map(Number);
assert.equal((d.match(/class="source-panel-header"/g)||[]).length,1);
assert.equal((d.match(/class="source-target-cell"/g)||[]).length,6);
assert.equal((d.match(/class="source-target-placeholder"/g)||[]).length,34);
assert(n.includes('data-records="2"'),'The identical reciprocal resource alias retains its two source records');
assert.equal((n.match(/class="network-node"/g)||[]).length,19);
assert.equal((n.match(/class="lr-ribbon reviewed-network-link"/g)||[]).length,13);
const nodes=new Map();for(const p of rows)for(const [pop,gene,fc] of [[p.CA1_sublayer,p.CA1_gene,p.CA1_log2FC],[p.IN_cluster,p.IN_gene,p.IN_log2FC]])nodes.set(pop+'|'+gene,fc);
for(const [id,fc] of nodes){const [pop,gene]=id.split('|');assert(n.includes('data-population="'+pop+'" data-gene="'+gene+'" data-log2fc="'+fc+'"'));}
const edgeGroups=[...n.matchAll(/<g class="lr-ribbon reviewed-network-link"[^>]*data-key="([^"]+)"[^>]*data-binding="([^"]+)"[^>]*data-direction="([^"]+)"[^>]*>([\s\S]*?)<\/g>/g)];
for(const g of edgeGroups){
 const p=rows.find(p=>[p.source,p.ligand,p.target,p.receptor].join('|')===g[1]);assert(p);assert.equal(g[2],p.binding_status);
 const expected=p.molecular_mode==='adhesion'?'both':p.molecular_mode==='signal'?(p.corrected_source.startsWith('CA1')?'right':'left'):'none';assert.equal(g[3],expected);
 assert.equal(g[4].includes('marker-start='),['both','left'].includes(expected));assert.equal(g[4].includes('marker-end='),['both','right'].includes(expected));
}
assert(d.includes('not binding confidence')||d.includes('not factor loadings'));
assert(d.includes('not a negative binding test')&&n.includes('not interaction strength'));
assert(d.includes('SST parent')&&n.includes('SST parent')&&!d.includes('C6.0')&&!n.includes('C6.0'));
const variants={source_target:d,bipartite:n};
for(const metric of ['CA1','IN','rank']){
 settings.sourceDotMetric=metric;const s=dot();assert.equal((s.match(/class="source-target-dot"/g)||[]).length,6);assert(!/(?:NaN|undefined|Infinity)/.test(s));
 if(metric==='rank'){assert(s.includes('Lower = stronger')&&s.includes('not binding confidence'));variants.source_target_rank=s;}
 for(const p of rows.filter(p=>p.corrected_source===settings.sourceDotSource))assert(s.includes('data-native-rank="'+p.magnitude_rank+'"'));
}
Object.assign(settings,{sourceDotSource:'IN_C6',sourceDotWidth:'480',sourceDotMetric:'CA1',sourceDotFullCaption:false});
const single=dot();variants.source_target_single=single;assert.equal((single.match(/class="source-target-cell"/g)||[]).length,6);assert.equal((single.match(/class="source-target-placeholder"/g)||[]).length,34);assert.equal((single.match(/class="source-target-colored-wire"/g)||[]).length,2);
settings.sourceDotMetric='rank';variants.source_target_single_rank=dot();settings.sourceDotMetric='CA1';
settings.sourceDotWires=false;assert(!dot().includes('class="source-target-colored-wire"'));settings.sourceDotWires=true;
for(const [source,count] of [['CA1_Superficial',4],['CA1_Deep',2],['IN_C1',1],['IN_C6',6]]){settings.sourceDotSource=source;const out=dot();assert.equal((out.match(/class="source-panel-header"/g)||[]).length,1);assert.equal((out.match(/class="source-target-cell"/g)||[]).length,count);for(const p of rows.filter(p=>p.corrected_source===source))assert(out.includes('data-native-rank="'+p.magnitude_rank+'"'));}
settings.sourceDotSource='all';assert.equal((dot().match(/class="source-panel-header"/g)||[]).length,1,'An old all-source setting must fall back to one panel');settings.sourceDotSource='IN_C6';
settings.sourceDotBackground=false;assert(!dot().includes('class="source-target-placeholder"'));settings.sourceDotBackground=true;
for(const width of ['700','1040','1600'])for(const font of ['12','18']){
 Object.assign(settings,{sourceDotWidth:width,networkWidth:width,fontsize:font});const a=dot(),b=network();assert(!/(?:NaN|undefined|Infinity)/.test(a+b));assert(a.includes('font-size="'+font+'"')&&b.includes('font-size="'+font+'"'));
 if(width==='700'&&font==='18'){variants.source_target_large=a;variants.bipartite_large=b;}
}
ctx.rows=rows.filter(p=>p.CA1_gene==='Ptn');assert.equal((network().match(/class="lr-ribbon reviewed-network-link"/g)||[]).length,2);
assert.equal((network().match(/class="network-node"/g)||[]).length,3);
ctx.rows=[];assert(dot().includes('No candidates match')&&network().includes('No candidates match'));
assert.equal(JSON.stringify(rows),before,'No model, RNA value, binding tier or archived row is changed');
assert(html.includes('data-view="source-target"')&&html.includes('data-view="bipartite"'));
const published=fs.readFileSync(path.resolve(root,'../../site/synaptic_evidence/index.html'),'utf8');
const pdfTag='<script defer src="../vendor/jspdf.umd.min.js"></script>';
const pdfCode=fs.readFileSync(path.resolve(root,'../../site/vendor/jspdf.umd.min.js'),'utf8').replace(/<\/script/g,'<\\/script').split(/\n/).map(s=>s.trimEnd()).join('\n');
assert.equal(published.replace(pdfTag,()=>'<script>\n'+pdfCode+'\n</script>'),html,'Only the PDF helper differs; chart data and drawing code must be embedded and identical');
assert(!published.includes('fetch(url,{integrity:'),'No remote HTML fetch bootstrap may be required');
assert.equal((published.match(/<script\s[^>]*src=/g)||[]).length,1);assert(published.includes(pdfTag),'The only script asset is the deferred same-origin PDF helper');
assert(!html.includes('READER_ENTRY_START'));
const reader=fs.readFileSync(path.join(root,'reader/index.html'),'utf8');
assert(reader.includes('READER_ENTRY_START')&&!reader.includes('All four source panels'));
const guard=reader.match(/<!-- READER_ENTRY_START --><script>(.*?)<\/script><!-- READER_ENTRY_END -->/)[1];
let redirected;const loc={href:'file:///Users/example/project/analysis/synaptic_evidence_20261125/reader/index.html',search:'?x=1',hash:'',replace:url=>{redirected=url;}};
vm.runInNewContext(guard,{URL,location:loc});assert.equal(redirected,'file:///Users/example/project/analysis/synaptic_evidence_20261125/offline.html?x=1#source-target');
loc.hash='#bipartite';vm.runInNewContext(guard,{URL,location:loc});assert(redirected.endsWith('#bipartite'));
assert(html.includes("location.hash.slice(1):'source-target'"),'The page must open the single dotplot by default');
assert(html.includes('function sourceTargetDotFigure')&&html.includes('function bipartitePairFigure')&&!html.includes('<script src="pair_example_views.js"'));
if(process.env.SYNAPTIC_QA_DIR){fs.mkdirSync(process.env.SYNAPTIC_QA_DIR,{recursive:true});for(const [k,s] of Object.entries(variants))fs.writeFileSync(path.join(process.env.SYNAPTIC_QA_DIR,k+'.svg'),s);}
console.log(JSON.stringify({status:'PASS',source_records:rows.length,source_target_px:dims(d),bipartite_px:dims(n),occupied_cells:6,network_nodes:nodes.size,checks:'Exact saved RNA and ranks, all four populations, alias retention, 13 reviewed molecular directions, unsupported tips suppressed, truthful gray placeholders, independent display controls, empty filters and immutable sources'}));
