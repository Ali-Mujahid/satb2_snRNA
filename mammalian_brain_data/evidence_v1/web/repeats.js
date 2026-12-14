async function repeats(current){
 const [locus,frag,bind,signals]=await readall('TE_locus','TE_fragments','prior_binding_summary','TE_signal');
 if(!current())return;
 html('evbody',card(head('RepeatMasker  /  native coordinates','Repeat coverage across 12 assemblies')+controls(label('Reference interval','erwindow'),tools('erall'))+area('erall')+note('Bar lengths show the fraction of interval bases in each class. Multiple builds can represent one species. A shared repeat class does not establish insertion orthology.'))+
 card(head('Individual fragments','Explore the SATB2 neighbourhood')+controls(label('Assembly','erbuild'),label('Interval','erreg'),label('Repeat class','erclass'),label('Family','erfam'),label('Cell class','ercell'),label('Signal','erassay'),tools('erfrag'))+'<div class="evcall" id="erresult"></div>'+area('erfrag')+area('ercopies')+note('The table previews up to 250 matches. CSV includes every selected fragment. Signal units and track coverage differ by study. Mean signal is measured over covered bases within the 600 kb track window. A dash indicates missing coverage. RNA signal at an annotated repeat cannot establish TE-specific transcription.')+controls(dl('TE_fragments','TE_fragment_signals','TE_locus','TE_sources','TE_signal','TE_contact_bins','TE_ATAC_intervals')))+
 card(head('Reference studies','SATB2 binding and accessibility')+area('erbind')+note('Counts are binding peaks overlapping repeats, including peaks from outside the SATB2 locus. TE_half requires at least half the peak. Class counts can overlap. No binding experiment was matched to an individual RNA profile.')+controls(dl('prior_binding_summary','reference_binding_peaks','reference_triple_peaks','TE_reference_access','TE_uc2','TE_uc3','TE_uc4','TE_uc6','TE_Nott_peaks'))));
 grid('erbind',bind,['assembly','binding','peaks','TE_peaks','TE_half','LINE','SINE','LTR','DNA','RC']);
 const classes=['LINE','SINE','LTR','DNA','RC'],assemblies=unique(locus,'assembly'),labs={calJac3:'Marmoset',calJac4:'Marmoset',hg19:'Human',hg38:'Human',mm10:'Mouse',rheMac8:'Rhesus',rheMac10:'Rhesus',panTro5:'Chimpanzee',equCab3:'Horse',bosTau9:'Cattle',oryCun2:'Rabbit',rn7:'Rat'};
 const name=k=>labs[k]+' · '+k;
 options('erwindow',[['gene','Gene span'],['central_TSS','Selected TSS ±1 kb']]);
 $('erwindow').onchange=()=>{
  const a=locus.filter(r=>r.window===val('erwindow')).sort((a,b)=>+b.TE_pct- +a.TE_pct);
  let s=txt(12,21,'SATB2 · '+$('erwindow').selectedOptions[0].text+' · repeat coverage (%)','start',16);
  classes.forEach((c,j)=>s+=rect(454+j*87,8,15,15,coloring[j])+txt(475+j*87,21,c));
  const top=Math.max(10,Math.ceil(Math.max(...a.map(z=>+z.TE_pct))/10)*10);
  for(let i=0;i<6;i++)s+=line(196+120*i,50,196+120*i,420)+txt(196+120*i,44,i*top/5,'middle',12);
  for(let [i,r] of a.entries()){let x=196,y=55+i*30;s+=txt(182,y+15,name(r.assembly),'end');
   classes.forEach((k,j)=>{let pct=100*(+r[k])/(r.end-r.start),w=600*pct/top;s+=rect(x,y,w,19,coloring[j],k+' · '+f(r[k])+' bp · '+fmt(pct)+'%');x+=w});
   s+=txt(x+7,y+15,f(r.TE_pct)+'%')
  }
  plot('erall',svg(914,428,s),a,'SATB2_'+val('erwindow')+'_landscape')
 };$('erwindow').onchange();
 options('erbuild',assemblies.map(k=>[k,name(k)]),'hg38');options('erclass',['All',...classes]);options('erassay',['ATAC','RNA']);
 let measurements,seq=0;
 async function render(){
  const ev=++seq,asm=val('erbuild'),cell=val('ercell'),assay=val('erassay'),win=val('erreg'),interval=locus.find(z=>z.assembly===asm&&z.window===win);
  let lo=+interval.start,hi=+interval.end;
  if(win==='gene'){lo-=100000;hi+=100000}
  const a=frag.filter(z=>z.assembly===asm&&z.genoEnd>lo&&z.genoStart<hi&&(val('erclass')==='All'||val('erclass')===z.repClass)&&(val('erfam')==='All'||val('erfam')===z.repFamily));
  const byID=new Map();
  if(cell!=='Unavailable'){
   html('erresult','Reading fragment measurements…');
   if(!measurements)measurements=await read('TE_fragment_signals');
   if(!current()||ev!==seq)return;
   for(let z of measurements)if(z.assembly===asm&&z.cell===cell&&z.assay===assay)byID.set(z.fragment,z)
  }
  const rows=a.map(z=>{let s=byID.get(z.id);return {...z,cell,assay:cell==='Unavailable'?'NA':assay,covered_bp:s?.covered_bp??'NA',mean:s?.mean??'NA'}});
  const X=p=>120+740*(clip(p,lo,hi)-lo)/(hi-lo);
  let s=txt(12,23,name(asm)+' · '+interval.chrom+' · '+fmt(lo)+'–'+fmt(hi)+' bp · '+val('erfam'),'start',15);
  for(let j=0;j<6;j++){const pos=lo+(hi-lo)*j/5;s+=line(X(pos),62,X(pos),330)+txt(X(pos),52,(pos/1e6).toFixed(4),'middle',11)}
  classes.forEach((k,j)=>s+=txt(95,105+j*36,k,'end')+line(120,103+j*36,860,103+j*36));
  const start=locus.find(z=>z.assembly===asm&&z.window==='central_TSS'),tss=+start.start+1000;
  if(win==='gene')s+=rect(X(+interval.start),64,X(+interval.end)-X(+interval.start),6,'#274c61','Gene span');
  if(tss>=lo&&tss<=hi)s+=line(X(tss),62,X(tss),332,'#e55d28',2)+txt(X(tss),348,'TSS','middle',11);
  const max=Math.max(.001,...rows.map(z=>num(z.mean)||0));
  for(let z of rows){
   const j=classes.indexOf(z.repClass),x=X(+z.genoStart),w=Math.max(.8,X(+z.genoEnd)-x),title=z.id+' · '+z.repFamily+' · '+assay+' '+f(z.mean);
   s+=rect(x,91+j*36,w,23,coloring[j],title);
   if(num(z.mean)!=null){let h=56*(+z.mean)/max;s+=rect(x,328-h,w,Math.max(1,h),'#065b69',title)}
  }
  s+=txt(97,294,cell==='Unavailable'?'No track':cell,'end')+txt(97,310,cell==='Unavailable'?'':assay,'end',12);
  let n=rows.filter(z=>num(z.mean)!=null).length;
  html('erresult',fmt(a.length)+' annotated fragments · '+(n?fmt(n)+' with measured '+assay+' signal · maximum '+fmt(max):'No matched measurements in the current selection')+' · axis in Mb');
  plot('erfrag',svg(920,360,s),rows,'SATB2_'+asm+'_'+cell+'_fragments');$('erfragcsv').disabled=!rows.length;
  grid('ercopies',rows,['id','repClass','repFamily','repName','strand','genoStart','genoEnd','covered_bp','mean'])
 }
 const draw=()=>render().catch(fail);
 $('erclass').onchange=()=>{let a=frag.filter(z=>z.assembly===val('erbuild')&&(val('erclass')==='All'||val('erclass')===z.repClass));options('erfam',['All',...unique(a,'repFamily').sort()]);draw()};
 $('erbuild').onchange=()=>{
  let cells=unique(signals.filter(z=>z.assembly===val('erbuild')),'cell');
  options('ercell',cells.length?cells:['Unavailable'],val('ercell'));$('erassay').disabled=!cells.length;
  options('erreg',locus.filter(z=>z.assembly===val('erbuild')).map(z=>[z.window,z.window==='gene'?'Gene ±100 kb':z.window+' ±1 kb']));
  $('erclass').onchange()
 };
 $('erassay').onchange=$('ercell').onchange=$('erreg').onchange=$('erfam').onchange=draw;$('erbuild').onchange()
}
return {names,route}
})();
