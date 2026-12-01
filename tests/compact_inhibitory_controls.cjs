/* Scientific regression: presentation overrides cannot alter a saved DEG result. */
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib');
const root=path.join(__dirname,'..'),A=require('../site/ca1_layer_volcano/app.js');
for(const [key,folder,count] of [
 ['superficial','ca1_layer_volcano_20261127',1775],['deep','ca1_layer_volcano_20261127',742],
 ['in_c1','inhibitory_lr_volcano_20261127',27],['in_c6','inhibitory_lr_volcano_20261127',22]
]){
 const fit=JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(root,'analysis',folder,key+'.json.gz')))),snapshot=JSON.stringify(fit);
 const base=A.build(fit,{...A.defaults,fit:key}),gene=base.labelRows[0],styles={[gene.gene_id]:{dot:'#b24b7a',label:'#286951'}};
 assert.equal(base.degs.length,count);
 const common={...A.defaults,fit:key,'label-color':'#48206f','gene-styles':styles,custom:gene.gene_id};
 for(const dimensions of [{width:480,height:380,'show-title':false,'show-notes':false},{width:1200,height:850}]){
  const c=A.build(fit,{...common,...dimensions});
  assert.deepEqual(c.degs.map(r=>r.gene_id),base.degs.map(r=>r.gene_id));
  assert.deepEqual(c.visible.map(r=>r.gene_id),base.visible.map(r=>r.gene_id));
  const dot=c.ops.find(o=>o.status&&o.gene_id===gene.gene_id),label=c.ops.find(o=>o.role==='gene-label'&&o.gene_id===gene.gene_id);
  assert.equal(dot.fill,'#b24b7a');assert.equal(dot.r,2.4);assert.equal(label.fill,'#286951');assert.equal(label.size,15);
  assert(c.ops.filter(o=>o.role==='gene-label'&&o.gene_id!==gene.gene_id).every(o=>o.fill==='#48206f'));
  const svg=A.svg(c);assert(svg.includes('fill="#b24b7a"'));assert(svg.includes('fill="#286951"'));
  assert(/Gene.*colou?rs.*(customized|override)/.test(c.ops.filter(o=>o.type==='text').map(o=>o.t).join(' ')));
 }
 assert.doesNotThrow(()=>A.build(fit,{...A.defaults,fdr:1e-12}));
 assert.throws(()=>A.build(fit,{...common,'gene-styles':{'not-a-gene':{dot:'#aaaaaa'}}}),/does not belong/);
 assert.throws(()=>A.build(fit,{...common,'gene-styles':{[gene.gene_id]:{dot:'red" onclick="bad()'}}}),/valid dot and label/);
 assert.throws(()=>A.build(fit,{...common,'label-color':'not-a-colour'}),/valid six-digit/);
 assert.equal(JSON.stringify(fit),snapshot);
 console.log(`${key}: ${count} DEGs preserved; individual/global colours, fixed marks and labels, small/large reflow and invalid-style safeguards PASS`);
}
