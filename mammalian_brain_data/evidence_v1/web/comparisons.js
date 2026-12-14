function quant(a,p){let i=(a.length-1)*p,j=Math.floor(i);return a[j]+(a[Math.ceil(i)]-a[j])*(i-j)}
const sig=r=>r?'p '+f(r.p)+'   ·   q '+f(r.q??r.BH_all):'Descriptive only';
function boxchart(title,axis,groups,paired){
 groups=groups.filter(z=>z.a.length);
 const w=Math.max(780,groups.length*134+100),h=420,step=(w-100)/groups.length;
 const vals=groups.flatMap(g=>g.a.map(r=>r.v)),lo=Math.min(0,...vals),hi=Math.max(0,...vals)||1;
 const Y=v=>332-(v-lo)*260/(hi-lo),X=j=>67+(j+.5)*step;
 let s=txt(12,21,title,'start',16)+txt(12,43,axis,'start',12,'#38667c');
 for(let i=0;i<6;i++){let v=lo+i*(hi-lo)/5;s+=line(67,Y(v),w-32,Y(v))+txt(58,Y(v)+4,Math.round(v*100)/100,'end')}
 s+=line(67,Y(0),w-32,Y(0),'#92a7b3');
 let prev={};
 for(let [j,g] of groups.entries()){
  let a=g.a.map(r=>r.v).sort((a,b)=>a-b),mid=quant(a,.5),q1=quant(a,.25),q3=quant(a,.75),iqr=q3-q1;
  let low=a.find(v=>v>=q1-1.5*iqr),high=a.slice().reverse().find(v=>v<=q3+1.5*iqr),x=X(j),half=Math.min(47,step*.24),c=coloring[j%coloring.length],next={};
  if(paired)for(let {unit,v} of g.a)if(prev[unit]!=null)s+=line(X(j-1)+half,Y(prev[unit]),x-half,Y(v),'#bacbd4',.9);
  s+=line(x,Y(low),x,Y(high),c,2)+line(x-13,Y(low),x+13,Y(low),c,2)+line(x-13,Y(high),x+13,Y(high),c,2);
  s+=`<g fill-opacity=".19" stroke="${c}" stroke-width="1.6">${rect(x-half,Y(q3),half*2,Math.max(1,Y(q1)-Y(q3)),c,'IQR '+fmt(q1)+' – '+fmt(q3))}</g>`+line(x-half,Y(mid),x+half,Y(mid),c,3);
  s+='<g opacity=".72">';
  g.a.forEach(({unit,v},i)=>{next[unit]=v;s+=circle(x+(((i+1)*.61803)%1-.5)*half*1.6,Y(v),a.length>80?2.7:4,c,g.name+' · '+unit+' · '+fmt(v))});prev=next;
  s+='</g>'+txt(x,356,g.name,'middle',13)+txt(x,378,'n = '+a.length+' · '+fmt(mid),'middle',12,c)+txt(x,400,g.stat||'','middle',11)
 }
 return svg(w,h,s)
}
async function boxes(current){
 const [mo,ps,pt,ad,at,cl,ct,te,dev,plex,pltest,mtests]=await readall('mouse_paired','PFC_donors','PFC_tests','PsychAD_donors','PsychAD_TE_tests','PsychAD_TE_clinical','prior_group_tests','age_pathology_TE','developmental_TE','prior_plexus_units','prior_plexus_tests','atlas_combined_tests');
 if(!current())return;
 html('evbody',card(head('Independent units','Donor and animal distributions')+controls(label('Study','ebstudy'),'<div id="ebfilters" class="selects"></div>',tools())+'<div id="ebtest" class="evcall"></div>'+area('chart')+note('Each point represents one source unit. The number beside n is the median. Boxes span the interquartile range and whiskers extend to observations within 1.5 times that range. Paired observations are joined. Hover for values. Adjusted p-values (q) use the families specified in each source table.')+'<div id="ebdata" class="selects"></div>'));
 options('ebstudy',[['mouse','Mouse · hypothalamus'],['ad','Human · paired RNA and ATAC'],['clin','Human · age and pathology'],['pfc','Primate · prefrontal cortex'],['dev','Human · developing cortex'],['plex','Mouse · choroid plexus']]);
 const set=(name,arr,sel)=>{let id='eb'+name;$('ebfilters').insertAdjacentHTML('beforeend',label(name.replace('_',' '),id));options(id,arr,sel);return val(id)};
 function update(){
  const study=val('ebstudy'),old={};$('ebfilters').querySelectorAll('select').forEach(el=>old[el.id]=el.value);html('ebfilters','');
  const pick=(name,arr,def)=>set(name,arr,old['eb'+name]||def);
  let title='',axis='SATB2 detected (%)',desc='',keys=[],groups=[],paired=false,rows=[];
  function add(name,r,key,unit='unit',stat=''){
   r=r.filter(z=>num(z[key])!=null);groups.push({name,stat,a:r.map(z=>({v:+z[key],unit:z[unit]}))});
   for(let z of r)rows.push({series:name,measurement:key,value:z[key],...z})
  }
  if(study==='mouse'){
   let lin=pick('Lineage',[['GLU','Glutamatergic'],['GABA','GABAergic']]),gate=pick('Selection',['cluster','markers']);
   let r=mo.filter(z=>z.lin===lin&&z.selection===gate);title='Control mice · '+r[0].target+' · '+gate;paired=true;
   add('Target cluster',r,'pct');add('Other '+lin,r,'pct_rest');keys=['mouse_paired','atlas_combined_tests'];
   const test=mtests.find(z=>z.code==='CX000'&&z.target===r[0].target&&z.family===(gate==='cluster'?'Ntg_line':'marker_line'));desc='Paired sign test · '+sig(test)+' · '+r.filter(z=>+z.difference>0).length+' of '+r.length+' mice show higher detection in the target cluster.'
  }else if(study==='pfc'){
   let sp=pick('Species',unique(ps,'species'),'human'),r=ps.filter(z=>z.species===sp);title=speciesName(sp)+' · prefrontal cortex';paired=true;
   for(let c of ['ExN','InN','Glia','NNC'])add(c,r.filter(z=>z.cell===c),'SATB2_pct','unit',c==='ExN'?'Reference':sig(pt.find(z=>z.species===sp&&z.comparator===c)));
   keys=['PFC_donors','PFC_tests'];desc='Paired sign tests against excitatory neurons (ExN). Four donors per species limit the attainable significance.'
  }else if(study==='ad'){
   let reg=pick('Region',unique(ad,'region')),gate=pick('Gate',['markers','all']),r=ad.filter(z=>z.region===reg&&z.gate===gate),cell=pick('Cell',unique(r,'cell'),'Astro');
   r=r.filter(z=>z.cell===cell);title=reg+' · '+cell+' · '+gate;axis='Adjusted accessibility difference (percentage points) · SATB2 detected minus undetected';
   for(let k of ['promoter','TE_any','TE50','nonTE','LINE','SINE','LTR','DNA']){let test=at.find(z=>z.region===reg&&z.gate===gate&&z.cell===cell&&z.feature===k);add(k,r,k,'unit',test?'q '+f(test.BH_all):'Untested')}
   keys=['PsychAD_TE_tests','PsychAD_donors','PsychAD_joint','PsychAD_per_peak'];desc='Sign tests against zero by feature set. Each donor has ≥10 nuclei in each RNA group. TE50 requires ≥50% peak overlap. Sets differ in size and can overlap. Only eligible groups appear.'
  }else if(study==='clin'){
   const reg=pick('Region',unique(cl,'region')),a=cl.filter(z=>z.region===reg),cell=pick('Cell',unique(a,'cell_type'),'Astro'),r=a.filter(z=>z.cell_type===cell);
   const factor=pick('Compare',['condition','age_band']),k=pick('Endpoint',['RNA_pct','ATAC_pct','joint_pct','TE_peak_pct']);
   title=reg+' · '+cell+' · '+factor.replace('_',' ');axis=k.replace('_pct',' detection (%)');
   const ref=factor==='condition'?'control':'<70',order=factor==='condition'?['control','early','late']:['<70','89+'];
   for(let c of order){let test=(k==='TE_peak_pct'?te:ct).find(z=>z.region===reg&&(z.cell_type||z.cell)===cell&&z.factor===factor&&(z.case||z.group)===c&&(!z.endpoint||z.endpoint===k));add(c,r.filter(z=>z[factor]===c),k,'unit_id',c===ref?'Reference':sig(test))}
   desc='PsychAD · Mann–Whitney comparisons against '+esc(ref)+' with ≥10 donors per group. Shown donors have ≥20 profiles. Age and pathology can be confounded. TE peaks have a separate correction family.';keys=['PsychAD_TE_clinical','prior_group_tests','age_pathology_TE']
  }else if(study==='dev'){
   let d=pick('Dataset',unique(dev,'Dataset'),'herring'),r=dev.filter(z=>z.Dataset===d),c=pick('Lineage',unique(r,'Lineage')),k=pick('Feature',['TE_peak_pct','promoter_pct','bound_peak_pct']);title='Developing cortex · '+d+' · '+c;axis=k.replace('_pct',' detection (%)');
   for(let g of ['2nd trimester','0-1 years','1-2 years','2-4 years','4-10 years','10-20 years','Adult'])add(g,r.filter(z=>z.Age_Range===g&&z.Lineage===c),k,'Individual');
   desc='Descriptive ATAC data per source unit with ≥20 profiles. Unmeasured stages are omitted. Developmental RNA is from separate profiles.';keys=['developmental_TE','developmental_RNA']
  }else{
   let c=pick('Cell',unique(pltest,'cell_type')),k=pick('Endpoint',['RNA_pct','ATAC_pct','joint_pct']);title='Choroid plexus · '+c;axis=k.replace('_pct',' detection (%)');
   for(let g of ['P11','P60'])add(g,plex.filter(z=>z.Cell_Type===c&&z.Age===g&&+z.n>=20),k,'Sample');
   desc='Pooled mouse samples · exact permutation of age labels · '+sig(pltest.find(z=>z.cell_type===c&&z.endpoint===k));keys=['prior_plexus_units','prior_plexus_tests']
  }
  html('ebtest',desc);html('ebdata',dl(...keys));
  plot('chart',boxchart(title,axis,groups,paired),rows,'SATB2_'+study+'_boxplot')
 }
 $('ebstudy').onchange=()=>{html('ebfilters','');update()};$('ebfilters').onchange=update;update()
}
async function dots(current){
 let [targets,motor,plex]=await readall('target_markers','M1_evidence','prior_plexus_units');if(!current())return;
 html('evbody',card(head('Identity checks','SATB2 and lineage markers')+controls(label('RNA panel','edstudy'),label('Group','edslice'),label('Colour intensity','edmode'),tools())+'<div class="evcall" id="ednote"></div>'+area('chart')+note('Dot area represents the fraction detected, from 0 to 100%. Colour scales within each gene across the rows shown. A dash means unavailable. Hover to inspect values. These pooled summaries are descriptive.')+controls(dl('target_markers','M1_evidence','prior_plexus_units'),'<a href="#dots">More tissue, species and stage dot plots ↗</a>')));
 options('edstudy',['Focused populations','Motor cortex','Mouse choroid plexus']);
 function update(){
  const study=val('edstudy'),slice=val('edslice'),avg=val('edmode')==='Mean',rows=[];let detail='';
  if(study==='Focused populations'){
   for(let r of targets.filter(z=>z.state===slice))rows.push({...r,label:(r.code==='CX426'?'Human PB · ':r.cell.includes('MG')?'5XFAD · ':'Control · ')+r.cell});
   detail='Hypothalamus and pons · “positive” and “zero” split the profiles by SATB2 detection. Mean values use different source scales, so compare detection across studies.'
  }else if(study==='Motor cortex'){
   for(let r of motor.filter(z=>(slice==='All'||z.species===slice)&&num(z.n)>0))for(let gene of 'SATB2 SLC17A7 SLC17A6 GAD1 AQP4 MBP P2RY12 SNAP25 FOXP1'.split(' '))rows.push({label:r.species+' · '+r.cell,n:r.n,gene,pct:r[gene+'_pct'],mean:r[gene+'_mean']});
   detail='Motor cortex · source classes with measured RNA. Missing genes are omitted from the colour scale.'
  }else{
   for(let c of unique(plex,'Cell_Type'))for(let a of ['P11','P60']){let r=plex.filter(z=>z.Age===a&&z.Cell_Type===c),sum=k=>r.reduce((n,x)=>n+(+x[k]),0);
   if(sum('n'))for(let gene of 'Satb2 Aqp4 Slc17a7 Gad1 Ttr Pecam1 C1qa Mbp Pdgfra'.split(' '))rows.push({label:a+' · '+c,n:sum('n'),gene,pct:100*sum(gene)/sum('n')})}
   detail='Choroid plexus · all source pools combined by stage and cell type.'
  }
  html('ednote',detail);let genes=unique(rows,'gene'),labs=unique(rows,'label'),W=310+genes.length*72,H=130+labs.length*35;
  let s=txt(10,21,study+'   /   '+slice+'   /   colour by '+val('edmode'),'start',15);
  for(let [i,p] of [1,10,50,100].entries())s+=circle(W-320+i*78,20,13*Math.sqrt(p/100),'#248182',p+'%')+txt(W-300+i*78,24,p+'%');
  for(let [i,l] of labs.entries())s+=txt(274,118+i*35,l,'end')+line(285,114+i*35,W-10,114+i*35);
  for(let [j,k] of genes.entries()){
   let arr=rows.filter(z=>z.gene===k),key=avg?'mean':'pct',max=Math.max(.00000001,...arr.map(z=>num(z[key])||0)),x=317+j*72;
   s+=txt(x,73,k,'middle',12,k.toUpperCase()==='SATB2'?'#af3c21':'#16394b')+txt(x,89,'≤ '+fmt(max),'middle',10);
   for(let r of arr){let y=114+labs.indexOf(r.label)*35,t=r.label+' · '+k+' · n '+r.n+' · '+f(r.pct)+'%'+(r.mean?' · mean '+f(r.mean):'');
    s+=num(r.pct)==null?txt(x,y+3,'–','middle'):circle(x,y,Math.max(1.3,13*Math.sqrt(+r.pct/100)),+r.pct?color(pal,+r[key]/max):'#cdd8dd',t)}
  }
  plot('chart',svg(W,H,s),rows,'SATB2_marker_dots')
 }
 $('edstudy').onchange=()=>{const j=$('edstudy').selectedIndex;options('edslice',[['all','positive','zero'],['All',...unique(motor,'species')],['P11 & P60']][j]);options('edmode',j===2?['Detection (%)']:['Detection (%)','Mean']);update()};
 $('edslice').onchange=$('edmode').onchange=update;$('edstudy').onchange()
}
