'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib'),crypto=require('node:crypto');
global.window=global;global.SATB2_NO_AUTO_INIT=true;
require('../site/v2_features.js');require('../site/presentation_layouts.js');require('../site/display_controls.js');require('../site/data/c6_subclusters.js');require('../site/data/umap_figure_palette.js');
const U=require('../site/umap_publication.js');require('../site/app.js');
const manifest=JSON.parse(fs.readFileSync('site/data/manifest.json'));
const out=path.resolve('publication_build/umap_publication_20261201');fs.mkdirSync(out,{recursive:true});
const digest=x=>crypto.createHash('sha256').update(x).digest('hex');
const receipts=[];
async function actual(population,annotation,expected){
  const m=structuredClone(manifest);m.defaults={...m.defaults,population,branch:'original_full',annotation,tab:'umap'};
  const app=await SATB2_APP.init({manifest:m,headless:true,ignoreSavedState:true,shardLoader:async(id,d)=>({encoding:'json',data:JSON.parse(zlib.gunzipSync(fs.readFileSync('site/'+d.path)))})});
  app.state.umapColorPreset='figure';app.state.umapPresetLabels=true;app.state.umapLabelMode='id';
  const before=JSON.stringify(app.active.seurat.coords),scene=app.umapPublicationScene('seurat'),p=U.compose(scene),svg=U.svg(p,scene);
  assert.equal(scene.points.length,expected);assert.equal(p.points.length,expected);assert.equal((svg.match(/data-nucleus-id=/g)||[]).length,expected);assert(!svg.includes('<image'));assert(svg.includes('<text '));assert(svg.includes('<metadata>'));assert.equal(p.metadata.source_coordinates_modified,false);
  assert.equal(new Set(scene.points.map(p=>p.nucleusId)).size,expected);
  for(const q of scene.points)assert.equal(q.color,SATB2_UMAP_FIGURE_PALETTE[population][q.clusterId]);
  const count=annotation==='c6_program'?22:population==='Inhibitory'?20:11;assert.equal(scene.legend.length,count);
  if(annotation==='c6_program'){app.state.c6Names['6.0']='SST custom marker-based label';assert(app.umapPublicationScene('seurat').legend.some(e=>e.clusterId==='6.0'&&e.label.includes('SST custom marker-based label')));delete app.state.c6Names['6.0'];}
  const small=U.compose(scene,{widthMM:85,heightMM:70}),large=U.compose(scene,{widthMM:240,heightMM:160});assert.equal(small.font,large.font);assert.equal(scene.size,app.state.pointSize);assert.equal(small.points.length,large.points.length);
  const p300=U.compose(scene,{dpi:300}),p1200=U.compose(scene,{dpi:1200});const d300=U.pngDimensions(p300),d1200=U.pngDimensions(p1200);assert(Math.abs(d1200.width/d300.width-4)<.002);assert(Math.abs(d1200.height/d300.height-4)<.002);
  const key='seurat|'+population+'|original_frozen|1';app.state.umapLabels[key]='Custom & editable <label>';app.state.colors[key]='#123abc';
  const custom=app.umapPublicationScene('seurat');assert(custom.points.some(q=>q.clusterId==='1'&&q.color==='#123abc'));assert(custom.legend.some(e=>e.label.includes('Custom & editable <label>')));assert(U.svg(U.compose(custom),custom).includes('&amp; editable &lt;label&gt;'));
  delete app.state.colors[key];delete app.state.umapLabels[key];
  const sourceXY=scene.points.map(p=>[p.sourceX,p.sourceY]);app.state.layoutMode='compact';app.state.spacing=.85;const compact=app.umapPublicationScene('seurat');assert(compact.displayOnly);assert.equal(compact.points.length,expected);assert.deepEqual(compact.points.map(p=>[p.sourceX,p.sourceY]),sourceXY);assert(compact.points.some((p,i)=>p.x!==scene.points[i].x));assert(U.svg(U.compose(compact),compact).includes('DISPLAY LAYOUT'));
  app.state.layoutMode='original';app.state.spacing=1;assert.deepEqual(app.umapPublicationScene('seurat').points.map(p=>[p.x,p.y]),scene.points.map(p=>[p.x,p.y]));assert.equal(JSON.stringify(app.active.seurat.coords),before);
  app.state.umapCondition='WT';const wt=app.umapPublicationScene('seurat');app.state.umapCondition='cKO';const cko=app.umapPublicationScene('seurat');assert.equal(wt.points.length+cko.points.length,expected);assert.deepEqual(wt.frame,cko.frame);
  fs.writeFileSync(path.join(out,population+'_'+annotation+'.svg'),svg);fs.writeFileSync(path.join(out,population+'_'+annotation+'_compact.svg'),U.svg(U.compose(compact),compact));
  receipts.push({population,annotation,nuclei:expected,categories:count,WT:wt.points.length,cKO:cko.points.length,SVG_bytes:svg.length,coordinate_payload_unchanged:true,all_selected_nuclei_vector_marks:true,figure_colors_exact:true,PNG_1200dpi:d1200,SVG_sha256:digest(svg)});
}
(async()=>{
  const palette=SATB2_UMAP_FIGURE_PALETTE;assert.equal(digest(fs.readFileSync(palette.source)),palette.sha256);
  assert.equal(palette.CA1_ProS['1'],'#3387bd');assert.equal(palette.CA1_ProS['2'],'#d63c4f');assert.equal(palette.CA1_ProS['8'],'#8c40b0');assert.equal(palette.Inhibitory['1'],'#d54700');assert.equal(palette.Inhibitory['2'],'#ff7d78');assert.equal(palette.Inhibitory['6.0'],'#00a678');
  await actual('CA1_ProS','cluster_id',27703);await actual('Inhibitory','cluster_id',8911);await actual('Inhibitory','c6_program',8911);
  const fixture={title:'Escaped <UMAP>',subtitle:'WT & cKO',points:[{x:1,y:2,color:'#123456',clusterId:'A',nucleusId:'id<1',clusterText:'long editable label',sourceX:1,sourceY:2}],frame:{xmin:0,xmax:2,ymin:0,ymax:4},size:1.2,opacity:.85,showLabels:true,legend:[{label:'A & B',color:'#123456'}],notice:'Original coordinates',metadata:{source_coordinates_modified:false}};
  assert(!U.svg(U.compose(fixture,{transparent:true}),fixture).includes('width="100%"'));
  assert.throws(()=>U.pngDimensions(U.compose(fixture,{widthMM:400,heightMM:400,dpi:1200})),/megapixels|pixels/);
  assert.equal(U.compose(fixture,{view:'viewport',dpi:600}).options.view,'viewport');
  for(const p of U.compose(fixture).labels)assert(p.box.x>=0&&p.box.y>=0);
  const html=fs.readFileSync('site/index.html','utf8');for(const id of ['pub-width','pub-height','pub-dpi','pub-edit-label','pub-edit-color','pub-in-compact'])assert(html.includes('id="'+id+'"'));for(const t of ['scanpy','seurat'])for(const f of ['svg','png'])assert(html.includes(`data-umap-publication="${t}:${f}"`));
  fs.writeFileSync('tests/umap_publication_acceptance.json',JSON.stringify({status:'PASS',source:'Existing local source-bound coordinate payloads; no model fits',receipts},null,2)+'\n');
  console.log('PASS: full-nucleus SVGs, exact saved palettes, editable text, same WT/cKO frame, independent physical font and dot size, compact/source recovery, PNG size checks, 20 parents and 22 C6-split categories.');
})().catch(err=>{console.error(err);process.exitCode=1;});
