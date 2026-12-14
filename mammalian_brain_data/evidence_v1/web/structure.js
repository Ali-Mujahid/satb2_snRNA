async function structure(current){
 const [idx,dom,ab,pc,ins,te,sig,pro,loci,refdom,mat]=await Promise.all(['START_map_index','domains','AB_compartments','PC1_profiles_TE','insulation','TE_contact_bins','TE_signal_bins','TE_promoter_contacts','TE_locus','domain_reference'].map(read).concat(unpack('matrices.bin')));
 if(!current())return;
 html('evbody',card(head('Motor cortex  /  pooled methyl-3C','SATB2 contacts, compartments and local domains')+
 controls(label('Mammal','ehsp'),label('Source class','ehcell'),label('Insulation window (kb)','ehwin'),label('Repeat coverage','ehte'),label('Heatmap','ehpal'),btnF(docs[1],'Contact atlas'))+'<div id="ehstats" class="evcall"></div>')+
 '<div class="evhic">'+card('<div class="row"><h3>Observed contacts</h3><button class="quiet" id="ehpng">↓ PNG</button><button id="ehcsv">↓ CSV</button></div><canvas id="ehi" width="960" height="960" aria-label="Observed contact matrix"></canvas><div id="ehlegend"></div><p id="ehpoint" class="note"></p>')+
 card('<div class="row"><h3>Aligned genomic tracks</h3>'+controls(tools('ehtracks'))+'</div>'+area('ehtracks')+note('Blue marks the transcription start site (TSS). Dashed lines mark stable boundaries. Orange dots mark qualifying insulation minima. Bars use independent vertical scales. Empty intervals have no available measurement or a zero-height bar. Hover on a bar for its value.'))+'</div>'+
 card(head('TADs and boundaries','Published reference calls')+controls(label('Reference interval type','ehdom'),label('Native assembly','ehbuild'),dl('domain_reference'))+area('ehtad')+
 note('Published domains, boundaries and PC1 come from separate source assays. Inspect the source filename for tissue and resolution. Wernicke PC1 tracks were identical across fractions and are excluded from between-fraction comparisons. A candidate span inferred from local insulation minima is exploratory. The reference calls are displayed independently of the motor cortex selection.'))+
 card(head('Data and definitions','Interpret the measurements')+'<p>Compartment consensus requires agreement of gene-density-oriented PC1 at 250 and 500 kb. Local quality checks require at least 10,000 contacts beyond adjacent bins, ≥80% valid bins and a valid start bin. The 200 kb minimum must recur within 50 kb at 100 or 300 kb to qualify as stable. A span requires stable edges on both sides of the TSS.</p>'+controls(dl('START_map_index','AB_compartments','PC1_qc','PC1_profiles_TE','domains','boundary_calls','insulation','TE_matrix_pixels','TE_promoter_contacts','TE_signal_bins'),'<a href="#loops">View aggregates ↗</a>')));
 options('ehsp',unique(idx,'species'));options('ehwin',['100','200','300'],'200');options('ehte',['All','LINE','SINE','LTR','DNA','RC']);options('ehpal',['Ember','Ocean']);
 function update(){
  const sp=val('ehsp'),cell=val('ehcell'),match=r=>r.species===sp&&r.cell===cell,d=dom.find(match),comp=ab.find(match),page=idx.find(match).page;
  const {start,chrom,values}=mat[sp+'_'+cell],end=start+3000000,anchor=+loci.find(r=>r.assembly===d.assembly&&r.window==='central_TSS').start+1000,bin=Math.floor((anchor-start)/25000);
  const a=te.filter(r=>r.species===sp),edges=(d.edges||'').split('|').map(num).filter(x=>x>0),prefix=sp+'_'+cell;
  const subt=`${d.assembly} · ${chrom} · ${fmt(start)}–${fmt(end)} bp · atlas p. ${page}`;
  html('ehstats',`<b>${subt}</b> &nbsp; / &nbsp; Compartment ${d.consensus} (250 kb ${comp.call250}, 500 kb ${comp.call500}) &nbsp; / &nbsp; ${d.qc==='True'?'Local QC passed':'Below local QC threshold'} · ${d.valid_bins}/120 valid bins · ${edges.length} stable boundaries &nbsp; / &nbsp; ${num(d.span_kb)==null?'No flanking span resolved':'Candidate domain '+f(d.left)+'–'+f(d.right)+' bp · '+f(d.span_kb)+' kb · '+f(d.TE_domain_pct)+'% TE'}`);
  const m=$('ehi'),ctx=m.getContext('2d'),maximum=Math.max(1,...values),colors=val('ehpal')==='Ocean'?pal:['#fcfbf3','#f5c087','#d34938','#431e46'];
  const matrix=Array.from({length:120},()=>[]),raw=[],mul=8;let i=0;
  for(let r=0;r<120;r++)for(let c=r;c<120;c++){
   const v=values[i++];matrix[r][c]=matrix[c][r]=v;
   ctx.fillStyle=color(colors,Math.log1p(v)/Math.log1p(maximum));ctx.fillRect(r*mul,c*mul,mul,mul);ctx.fillRect(c*mul,r*mul,mul,mul);
   raw.push([sp,cell,d.assembly,chrom,a[r].start,a[c].start,v,a[r].TE_pct,a[c].TE_pct])
  }
  ctx.lineWidth=2;ctx.strokeStyle='#006da9';ctx.beginPath();let u=bin*mul+4;ctx.moveTo(u,0);ctx.lineTo(u,960);ctx.moveTo(0,u);ctx.lineTo(960,u);ctx.stroke();ctx.setLineDash([6,6]);ctx.strokeStyle='#14605c';ctx.beginPath();
  for(let p of edges){let x=(p-start)/25000*mul;ctx.moveTo(x,0);ctx.lineTo(x,960);ctx.moveTo(0,x);ctx.lineTo(960,x)}ctx.stroke();ctx.setLineDash([]);
  html('ehlegend',`<div class="strip">0 <i class="legendbar" style="background:linear-gradient(90deg,${colors.join(',')})"></i> ${fmt(maximum)} counts · log(1 + count)</div>`);
  const hint='25 kb bins · both axes increase from '+fmt(start)+' bp. Hover for contacts and TE fractions.';
  $('ehpoint').textContent=hint;
  m.onpointermove=e=>{const b=m.getBoundingClientRect(),x=clip(Math.floor(120*(e.clientX-b.left)/b.width),0,119),y=clip(Math.floor(120*(e.clientY-b.top)/b.height),0,119);
  $('ehpoint').textContent=`${fmt(matrix[y][x])} contacts · ${f(a[x].start)} (${f(a[x].TE_pct)}% TE) × ${f(a[y].start)} (${f(a[y].TE_pct)}% TE)`};
  m.onpointerleave=()=>$('ehpoint').textContent=hint;
  $('ehcsv').onclick=()=>csv([['species','cell','assembly','chrom','start1','start2','observed','TE1_pct','TE2_pct'],...raw],prefix+'_25kb');
  $('ehpng').onclick=()=>{let img=document.createElement('canvas');img.width=1000;img.height=1096;let z=img.getContext('2d');z.fillStyle='white';z.fillRect(0,0,1000,1096);z.fillStyle='#153547';z.font='bold 22px Arial';z.fillText(prefix+'   /   '+subt,20,34,960);z.drawImage(m,20,55);z.font='19px Arial';z.fillText('25 kb bins · log(1 + count) · maximum '+fmt(maximum)+' · blue TSS bin · dashed stable boundaries',20,1055,960);img.toBlob(b=>save(b,prefix+'.png'))};
  const W=760,X=p=>150+(p-start)/3000000*580,tRows=[],tkey=val('ehte');
  let s=txt(10,21,sp+' · '+cell+' · '+d.assembly+' · '+chrom+' (Mb)','start',15),y=52;
  for(let j=0;j<=6;j++)s+=txt(X(start+500000*j),42,((start+500000*j)/1e6).toFixed(2),'middle',11);
  function track(title,rows,key,type=''){
   let mapped=rows.map(r=>{let lo=+(r.start||r.boundary||r.partner_start),hi=r.end?+r.end:lo+25000;
    let v=type==='te'&&tkey!=='All'?100*(+r[tkey])/(hi-lo):num(r[key]);return {lo,hi,v,hit:r.is_minimum==='True'}}).filter(r=>r.hi>start&&r.lo<end);
   let vals=mapped.map(r=>r.v).filter(v=>v!=null),min=Math.min(0,...vals),max=Math.max(0,...vals),Y=v=>y+52-(v-min)/(max-min||1)*50;
   s+=txt(4,y+19,title,'start',13)+txt(4,y+38,vals.length?fmt(min)+' to '+fmt(max):'Unavailable','start',11,'#5d7684')+rect(150,y+2,580,50,'#f3f6f7')+line(150,Y(0),730,Y(0),'#acc1ce');
   for(let {lo,hi,v,hit} of mapped){
    tRows.push({species:sp,cell,assembly:d.assembly,chrom,track:title,start:lo,end:hi,value:v,is_minimum:type==='ins'?hit:''});
    if(v==null)continue;let x=X(Math.max(start,lo)),width=X(Math.min(end,hi))-x,tipstr=title+' · '+fmt(lo)+'–'+fmt(hi)+' · '+fmt(v);
    s+=rect(x,Math.min(Y(v),Y(0)),Math.max(1,width-.3),Math.max(.5,Math.abs(Y(v)-Y(0))),type==='te'?'#8261a5':v<0?'#cc713d':'#258583',tipstr);
    if(hit)s+=circle(x,Y(v),3.7,'#e95318',tipstr)
   }y+=68
  }
  for(let n of ['250','500'])track('PC1 · '+n+' kb',pc.filter(r=>match(r)&&+r.bin_bp===n*1000),'PC1');
  track('Insulation · '+val('ehwin')+' kb',ins.filter(r=>match(r)&&r.window_kb===val('ehwin')),'score','ins');
  track(tkey+' TE (%)',a,'TE_pct','te');track('Promoter O/E',pro.filter(match),'obs_exp');
  for(let label of ['ATAC','RNA'])track(label+' · mean',sig.filter(r=>match(r)&&r.assay===label),'mean_signal');
  s+='<g pointer-events="none">'+line(X(anchor),50,X(anchor),y-13,'#006da9',1.8);
  for(let p of edges)s+=`<g stroke-dasharray="4 4">${line(X(p),50,X(p),y-13,'#14464c',1.2)}</g>`;
  s+='</g>'+txt(150,y+9,'TSS '+fmt(anchor)+' bp · O/E = observed / expected contacts','start',12);
  plot('ehtracks',svg(W,y+23,s),tRows,prefix+'_tracks')
 }
 $('ehsp').onchange=()=>{options('ehcell',unique(idx.filter(r=>r.species===val('ehsp')),'cell'),val('ehcell'));update()};
 for(let k of ['ehcell','ehwin','ehte','ehpal'])$(k).onchange=update;
 $('ehsp').onchange();
 options('ehdom',unique(refdom,'type'),'TAD');
 $('ehbuild').onchange=()=>grid('ehtad',refdom.filter(z=>z.assembly===val('ehbuild')&&z.type===val('ehdom')),['chrom','start','end','at_start_site','nearest_edge_bp','TE_pct','log2_insulation','PC1','source']);
 $('ehdom').onchange=()=>{options('ehbuild',unique(refdom.filter(z=>z.type===val('ehdom')),'assembly'));$('ehbuild').onchange()};$('ehdom').onchange()
}
