async function loops(current){
 const [anchors,plac,capture,la,ta,ba]=await readall('TE_loop_anchors','PLAC_PE','promoter_capture','loop_aggregate','aggregate_TSS','aggregate_boundaries');if(!current())return;
 html('evbody',card(head('Published interaction calls','Loop anchors and promoter partners')+controls(label('Assay','elas'),label('Source or fraction','elsrc'),tools('elarcs'))+'<div class="evcall" id="eldesc"></div>'+area('elarcs')+area('eltable')+controls(dl('TE_loop_anchors','HiC_loop_calls','PLAC_PE','enhancer_base_overlap','promoter_capture')))+
 card(head('Distance-normalised contact maps','Aggregate observed / expected contacts')+controls(label('Centre','eatype'),label('Mammal','easp'),label('Cell class','eagrp'),tools('eamat'))+'<div class="evag">'+area('eamat')+'<div id="eainfo"></div></div>'+controls(dl('aggregate_TSS','aggregate_boundaries','loop_aggregate','loop_pileups','boundary_rotation'))));
 options('elas',['Hi-C loops','PLAC-seq','Promoter capture']);
 function draw(){
  const j=$('elas').selectedIndex,sel=val('elsrc');
  let arr=[],rows=[],keys=[],desc='';
  if(!j){
   const parts=anchors.filter(r=>r.source===sel);
   for(let id of unique(parts,'record')){
    const [a,b]=parts.filter(r=>r.record===id).sort((a,b)=>a.anchor-b.anchor);
    const promoter=a.promoter==='True'||b.promoter==='True';
    arr.push([(+a.start+ +a.end)/2,(+b.start+ +b.end)/2,promoter,a.TE_pct,b.TE_pct]);
    rows.push({record:id,source:sel,assembly:a.assembly,chrom:a.chrom,start1:a.start,end1:a.end,start2:b.start,end2:b.end,promoter1:a.promoter,promoter2:b.promoter,TE1_pct:a.TE_pct,TE2_pct:b.TE_pct})
   }
   keys=['record','start1','end1','start2','end2','promoter1','promoter2','TE1_pct','TE2_pct'];
   desc='Orange marks calls with a promoter anchor. Other loops in this locus have no annotated promoter anchor.'
  }else if(j===1){
   rows=plac.filter(r=>r.cell===sel);keys=['prom_start','start','end','FDR','count','expected','PE_candidate','TE_pct','enhancer_TE_bp','enhancer_TEs'];
   for(let r of rows)arr.push([(+r.prom_start+ +r.prom_end)/2,(+r.start+ +r.end)/2,r.PE_candidate==='True',r.prom_TE_pct,r.TE_pct]);
   desc='Orange marks candidate promoter–enhancer contacts. The partner bin and the intersected enhancer can have different TE coverage. Candidate status does not establish regulatory activity.'
  }else{
   rows=capture.filter(r=>r.culture===sel);keys=['prom_point','TSS_distance','partner_point','score','partner_TE_1kb','partner_TE_id'];
   if(rows.every(r=>num(r.prom_point)==null||num(r.partner_point)==null)){
    html('eldesc',esc(sel)+' · No promoter partner reported at the source score cutoff of five. A missing call does not exclude a contact.');
    plot('elarcs',svg(920,115,txt(18,34,'Promoter capture · '+sel+' · '+rows[0].assembly,'start',15)+txt(18,80,'No qualifying pair in the supplied calls.','start',18,'#587084')),rows,'SATB2_'+sel+'_capture');
    grid('eltable',rows,keys);return
   }
   for(let r of rows)arr.push([+r.prom_point,+r.partner_point,r.within_2kb==='True',null,r.partner_TE_1kb]);
   desc='Orange marks capture points within 2 kb of the TSS. The source supplies points at a score cutoff of five. TE coverage is measured in a 1 kb partner window.'
  }
  const build=rows[0].assembly,xs=arr.flatMap(a=>a.slice(0,2)),lo=Math.min(...xs),hi=Math.max(...xs),X=p=>48+825*(p-lo)/(hi-lo||1);
  let s=txt(10,22,val('elas')+' · '+sel+' · '+build+' '+rows[0].chrom+' (Mb)','start',15)+line(48,232,873,232,'#547286',1.5);
  for(let n=0;n<6;n++){let p=lo+(hi-lo)*n/5;s+=txt(X(p),258,(p/1e6).toFixed(3),'middle',12)}
  arr.forEach(([a,b,hot,te1,te2],i)=>{
   const x=X(a),y=X(b),c=hot?'#cc5529':'#12788a',H=25+Math.sqrt(Math.abs(x-y)/825)*162,t='Row '+(i+1)+' · '+fmt(a)+' ↔ '+fmt(b)+' · TE '+f(te1)+'% / '+f(te2)+'%';
   s+=`<g data-arc="${i}" tabindex="0"><path d="M ${x} 232 Q ${(x+y)/2} ${232-2*H} ${y} 232" fill="none" stroke="${c}" stroke-opacity=".72" stroke-width="${hot?3:2}">${tip(t)}</path>${circle(x,232,3,c,t)}${circle(y,232,3,c,t)}</g>`
  });
  html('eldesc',arr.length+' pairs · '+arr.filter(a=>a[2]).length+' highlighted. '+desc+' Select an arc to locate its row.');
  plot('elarcs',svg(920,275,s),rows,'SATB2_'+sel+'_contacts');grid('eltable',rows,keys,rows.length);
  $('elarcs').querySelectorAll('[data-arc]').forEach(g=>{g.onclick=g.onfocus=()=>{let t=$('eltable').querySelectorAll('tbody tr');t.forEach((tr,i)=>tr.classList.toggle('evsel',i===+g.dataset.arc));$('eltable').scrollTop=t[+g.dataset.arc].offsetTop-t[0].offsetTop}})
 }
 $('elas').onchange=()=>{let j=$('elas').selectedIndex;options('elsrc',unique([anchors,plac,capture][j],['source','cell','culture'][j]),['Human Wernicke NeuN+','Olig2','cortical'][j]);draw()};
 $('elsrc').onchange=draw;$('elas').onchange();
 options('eatype',['Loop anchors','Transcription start','Stable boundary']);
 let data,part;
 function agg(){
  let r=part.filter(z=>z.group===val('eagrp')),j=$('eatype').selectedIndex,k=j?'mean_OE':'OE',lo=Math.min(...r.map(z=>+z.row)),n=unique(r,'row').length,w=410/n;
  let s=txt(8,21,val('eatype')+' · '+val('easp')+' · '+val('eagrp'),'start',15);
  for(let z of r){
   const v=num(z[k]),x=(+z.col-lo)*w+60,y=(+z.row-lo)*w+41;
   s+=rect(x,y,w+.1,w+.1,v==null?'#dce4e6':color(['#24679e','#fffdf6','#cd392a'],v/2),'Row '+z.row+' · column '+z.col+' · O/E '+f(v)+' · n '+(z.n??z.pairs));
   if(n<10)s+=txt(x+w/2,y+w/2+5,v==null?'–':v.toFixed(2),'middle',15)
  }
  for(let p of [lo,0,n+lo-1]){s+=txt(60+(p-lo+.5)*w,471,p,'middle',12)+txt(49,45+(p-lo+.5)*w,p,'end',12)}
  s+=txt(265,494,'Bin offset · 25 kb','middle',13);
  plot('eamat',svg(520,505,s),r,'SATB2_'+val('easp')+'_'+val('eagrp')+'_aggregate');
  html('eainfo','<h3>'+esc(val('eatype'))+' · '+esc(val('eagrp'))+'</h3><div class="strip">0 <i class="legendbar" style="background:linear-gradient(90deg,#24679e,#fffdf6,#cd392a)"></i> ≥2 O/E</div><p>'+(j===0?'Loop pileups sum observed and expected values. Within each map, a repeated pair of bins contributes once.':'Mean observed / expected contacts at each offset. The contributing count varies by pixel.')+'</p><p>White indicates the distance expectation. Gray marks unassessed entries. Hover over each pixel for its ratio and contributing count.</p>'+note('Pooled maps describe classes. They cannot be treated as independent biological replicates.'))
 }
 $('eatype').onchange=()=>{data=[la,ta,ba][$('eatype').selectedIndex];options('easp',unique(data,'species'),val('easp'));$('easp').onchange()};
 $('easp').onchange=()=>{part=data.filter(z=>z.species===val('easp'));options('eagrp',unique(part,'group'),val('eagrp'));agg()};$('eagrp').onchange=agg;$('eatype').onchange()
}
