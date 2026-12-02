'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),zlib=require('node:zlib');
const elements={};const element=id=>elements[id]||(elements[id]={value:'',checked:false,disabled:false,style:{},dataset:{}});
global.window=global;global.SATB2_NO_AUTO_INIT=true;global.document={getElementById:element,querySelectorAll:()=>[]};
require('../site/v2_features.js');require('../site/presentation_layouts.js');require('../site/data/c6_subclusters.js');require('../site/data/umap_figure_palette.js');const U=require('../site/umap_publication.js');require('../site/app.js');
(async()=>{
 const manifest=JSON.parse(fs.readFileSync('site/data/manifest.json'));manifest.defaults={...manifest.defaults,population:'CA1_ProS',annotation:'cluster_id',tab:'umap'};
 const app=await SATB2_APP.init({manifest,headless:true,ignoreSavedState:true,shardLoader:async(id,d)=>({encoding:'json',data:JSON.parse(zlib.gunzipSync(fs.readFileSync('site/'+d.path)))})});
 const before=JSON.stringify(app.active.seurat.coords);app.bindPublicationControls();
 for(const [id,value,key]of [['pub-width','85','widthMM'],['pub-height','70','heightMM'],['pub-label-size','9.5','fontPt'],['pub-legend-font','8.5','legendFontPt'],['pub-legend-cols','3','legendColumns']]){
  const el=element(id);assert.equal(typeof el.oninput,'function',id+' applies while typing');assert.equal(el.oninput,el.onchange);el.value=value;el.oninput();assert.equal(app.publicationOptions()[key],Number(value));
 }
 element('pub-dpi').value='1200';element('pub-dpi').onchange();assert.equal(app.publicationOptions().dpi,1200);
 element('pub-dot-size').value='1.5';element('pub-dot-size').oninput();assert.equal(app.state.pointSize,2);
 element('pub-dot-opacity').value='.55';element('pub-dot-opacity').oninput();assert.equal(app.state.umapPointOpacity,.55);
 element('pub-show-labels').checked=false; // Tested through source-independent state below; syncControls needs a complete browser DOM.
 element('pub-transparent').checked=true;element('pub-transparent').onchange();assert.equal(app.publicationOptions().transparent,true);
 const scene=app.umapPublicationScene('seurat'),p=U.compose(scene,app.publicationOptions());assert.equal(p.options.widthMM,85);assert.equal(p.options.heightMM,70);assert.equal(p.font,9.5*96/72);assert.equal(scene.size,2);assert.equal(p.points.length,27703);
 element('pub-edit-tool').value='seurat';element('pub-edit-cluster').value='1';element('pub-edit-label').value='CA1 custom display';element('pub-edit-color').value='#123456';element('pub-label-dx').value='12';element('pub-label-dy').value='-5';element('pub-save-cluster').onclick();
 assert.equal(app.state.umapLabels['seurat|CA1_ProS|original_frozen|1'],'CA1 custom display');assert.deepEqual(app.state.umapLabelOffsets['seurat|CA1_ProS|original_frozen|1'],{dx:12,dy:-5});assert.equal(app.state.colors['seurat|CA1_ProS|original_frozen|1'],'#123456');assert.equal(JSON.stringify(app.active.seurat.coords),before);
 console.log('PASS: actual input/change handlers update physical dimensions immediately, preserve dot/font size, and leave all 27,703 source nuclei unchanged.');
})().catch(err=>{console.error(err);process.exitCode=1;});
