'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const root=path.resolve(__dirname,'../analysis/synaptic_evidence_20261125');
const html=fs.readFileSync(path.join(root,'offline.html'),'utf8');
const payload=JSON.parse(html.match(/<script type="application\/json" id="sourceData">([\s\S]*?)<\/script>/)[1]);
const rows=payload.pairRoles,before=JSON.stringify(rows);
const settings={fontsize:'13',bindingWidth:'1180',bindingRowHeight:'110',caColor:'#187c78',inColor:'#934c89',uncertainColor:'#7f8b90',screenColor:'#9b742c',ribbonWidth:'80',ribbonOpacity:'70',ringWidth:'8',circosArrowSize:'24',caRingColor:'#187c78',inRingColor:'#934c89',arrowMode:'molecular'};
const ctx=vm.createContext({console,value:id=>settings[id]??'',$:id=>({checked:true}),esc:s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])),pop:s=>({CA1_Superficial:'CA1 superficial',CA1_Deep:'CA1 deep'}[s]||s.replace('IN_','IN ')),rows});
for(const file of ['pair_views.js','binding_views.js'])vm.runInContext(fs.readFileSync(path.join(root,'reader',file),'utf8'),ctx);
const render=name=>vm.runInContext(name+'(rows)',ctx);
const dimensions=svg=>svg.match(/^<svg[^>]* width="([\d.]+)" height="([\d.]+)"/).slice(1).map(Number);
const baseBinding=render('bindingFigure'),baseCircos=render('circosFigure');
const snapshot={...settings};
Object.assign(settings,{bindingWidth:'620',bindingRowHeight:'64',fontsize:'18',arrowMode:'synaptic'});
const stress=render('bindingFigure');Object.assign(settings,snapshot);
Object.assign(settings,{bindingWidth:'820',bindingRowHeight:'84',fontsize:'14'});
const compact=render('bindingFigure');
assert.equal(dimensions(compact)[0],820);
assert(dimensions(compact)[0]*dimensions(compact)[1]<dimensions(baseBinding)[0]*dimensions(baseBinding)[1]*.85,'Compact preset reduces area while keeping larger text');
assert(compact.includes('font-size="14"'));
assert.equal((compact.match(/class="binding-row"/g)||[]).length,14);
settings.bindingWidth='620';const narrow=render('bindingFigure');
assert.equal(dimensions(narrow)[0],620);assert(narrow.includes('font-size="14"'),'Width changes must not scale text');
assert(dimensions(narrow)[1]>=dimensions(compact)[1],'Narrow text wraps into taller rows');
settings.bindingRowHeight='160';assert(dimensions(render('bindingFigure'))[1]>dimensions(narrow)[1]);
Object.assign(settings,snapshot,{caColor:'#123456',inColor:'#654321',uncertainColor:'#445566',screenColor:'#665544',caRingColor:'#112233',inRingColor:'#332211',ringWidth:'28',circosArrowSize:'36'});
const styled=render('circosFigure');
for(const color of ['#123456','#654321','#445566','#665544','#112233','#332211'])assert(styled.includes(color));
assert.equal((styled.match(/class="circos-ring"/g)||[]).length,4);
assert.equal((styled.match(/stroke-width="28"/g)||[]).length,4);
assert.notEqual(baseCircos.match(/class="lr-arrowhead"[^>]* d="([^"]+)"/)[1],styled.match(/class="lr-arrowhead"[^>]* d="([^"]+)"/)[1]);
for(const mode of ['molecular','synaptic','resource']){
  settings.arrowMode=mode;
  const svg=render('circosFigure');
  const groups=[...svg.matchAll(/<g class="lr-ribbon"[^>]*data-direction="([^"]+)"[^>]*>([\s\S]*?)<\/g>/g)];
  assert.equal(groups.length,14);
  for(let i=0;i<rows.length;i++){
    ctx.p=rows[i];const direction=vm.runInContext('connectionMode(p)',ctx);
    assert.equal(groups[i][1],direction);
    const ends=[...groups[i][2].matchAll(/class="lr-arrowhead" data-end="([^"]+)"/g)].map(m=>m[1]);
    assert.deepEqual(ends,direction==='both'?['source','target']:direction==='forward'?['target']:direction==='reverse'?['source']:[]);
  }
  if(mode==='synaptic')assert.equal((svg.match(/class="lr-arrowhead"/g)||[]).length,2,'Unsupported synaptic directions remain tip-free');
  for(const width of ['620','820','1600'])for(const fontsize of ['12','18']){
    Object.assign(settings,{bindingWidth:width,bindingRowHeight:'64',fontsize});
    const binding=render('bindingFigure');assert(!/(?:NaN|Infinity|undefined)/.test(binding));assert.equal(dimensions(binding)[0],Number(width));
  }
}
ctx.rows=[];for(const figure of ['bindingFigure','circosFigure'])assert(/No (?:rows|candidates) match/.test(render(figure)));
ctx.rows=rows;
assert.equal(JSON.stringify(rows),before,'Presentation controls preserve all source rows and values');
const template=fs.readFileSync(path.join(root,'reader/index.html'),'utf8');
for(const id of ['bindingWidth','bindingRowHeight','compactBinding','ringWidth','circosArrowSize','caRingColor','inRingColor','uncertainColor','screenColor'])assert(template.includes('id="'+id+'"'));
// The actual export functions consume the same rendered figure and all input settings.
const exported=[],elements=Object.entries(settings).map(([id,value])=>({id,value,type:'range'}));
const app=vm.createContext({console,Blob,URL,setTimeout,Image:class{async decode(){this.width=960;this.height=633;}},document:{getElementById:()=>({}),querySelectorAll:selector=>selector.startsWith('#controls')?elements:[],createElement:tag=>tag==='canvas'?{getContext:()=>({drawImage(){}}),toDataURL:()=>'',toBlob:fn=>fn(new Blob(['PNG']))}:{}},window:{jspdf:{jsPDF:class{addImage(){}save(name){exported.push({name});}}}}});
let code=fs.readFileSync(path.join(root,'reader/evidence.js'),'utf8');
code=code.replace(/init\(\)\.catch\([\s\S]*$/,'');vm.runInContext(code,app);
app.figureInput=styled;app.rowsInput=rows;app.downloadRecords=exported;
vm.runInContext("view='circos';figure=figureInput;plottedRows=rowsInput;columns=[];saveBlob=(blob,name)=>downloadRecords.push({blob,name});",app);
(async()=>{
  for(const format of ['svg','json','png','pdf'])await vm.runInContext('save("'+format+'")',app);
  assert.equal(await exported.find(x=>x.name.endsWith('.svg')).blob.text(),styled);
  const state=JSON.parse(await exported.find(x=>x.name.endsWith('.json')).blob.text());
  for(const [id,val] of Object.entries(settings))assert.equal(state.settings[id],val);
  assert.deepEqual(state.data,rows);
  assert(exported.some(x=>x.name.endsWith('.png'))&&exported.some(x=>x.name.endsWith('.pdf')));
  if(process.env.SYNAPTIC_QA_DIR){
    fs.mkdirSync(process.env.SYNAPTIC_QA_DIR,{recursive:true});
    for(const [name,svg] of Object.entries({binding_default:baseBinding,binding_compact:compact,binding_narrow:narrow,binding_stress:stress,circos_default:baseCircos,circos_custom:styled}))fs.writeFileSync(path.join(process.env.SYNAPTIC_QA_DIR,name+'.svg'),svg);
  }
  console.log(JSON.stringify({status:'PASS',rows:rows.length,default_binding_px:dimensions(baseBinding),compact_binding_px:dimensions(compact),checks:'Independent compact typography, reflow, ring and arrow controls, scientific arrow semantics, source immutability, SVG/PNG/PDF export and complete JSON state'}));
})().catch(e=>{console.error(e);process.exitCode=1;});
