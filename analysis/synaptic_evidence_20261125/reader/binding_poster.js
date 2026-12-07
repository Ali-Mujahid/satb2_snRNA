'use strict';
// Reviewed protein roles, not reciprocal LIANA ligand/receptor labels.
function posterProteinRole(p,side){
  const gene=side==='CA1'?p.CA1_gene:p.IN_gene;
  if(p.molecular_mode==='adhesion'&&['Nrxn1','Nlgn1'].includes(gene))return 'A';
  if(p.binding_status==='unverified'&&gene==='App')return '?';
  if(gene==='Cntn5')return 'T';
  return p.corrected_source===(side==='CA1'?p.CA1_sublayer:p.IN_cluster)?'L':'R';
}
// Poster layout uses the same archived rows; no fitting or new biological assignments.
function posterBindingFigure(rows){
  const fs=figureNumber('fontsize',13,12,24),lh=fs*1.25,margin=12;
  const dot=value('heatmapStyle')==='dot',values=$('heatmapValues')?.checked===true;
  const roles=$('heatmapRoles')?.checked===true;
  const arrowWidth=Math.max(66,fs*4.8),labels=rows.flatMap(p=>[[p.CA1_gene,p.CA1_log2FC,posterProteinRole(p,'CA1')],[p.IN_gene,p.IN_log2FC,posterProteinRole(p,'IN')]]);
  const label=(g,n,r)=>g+(n>0?' ↑':n<0?' ↓':' =')+(roles?' · '+r:'')+(values?' '+plus(n):'');
  const measure=s=>Array.from(s).reduce((n,c)=>n+(/[ilI.,:;'!| ]/.test(c)?.29:/[MW@%]/.test(c)?.9:/[A-Z0-9]/.test(c)?.67:.56)*fs,0);
  const widest=Math.max(0,...labels.map(([g,n,r])=>measure(label(g,n,r))));
  const cellMin=Math.max(fs*7.6,widest+(dot?32:16));
  const width=Math.ceil(Math.max(figureNumber('heatmapWidth',600,460,1800),4*cellMin+arrowWidth+2*margin));
  const dx=(width-2*margin-arrowWidth)/4,xArrow=margin+2*dx;
  const xCol=[margin,margin+dx,xArrow+arrowWidth,xArrow+arrowWidth+dx];
  const maxRadius=figureNumber('heatmapDotSize',7,2,12);
  const dy=Math.max(figureNumber('heatmapRowHeight',24,20,80),Math.ceil(lh+6),dot?2*maxRadius+4:0);
  const maxEffect=Math.max(.01,...rows.flatMap(p=>[Math.abs(p.CA1_log2FC),Math.abs(p.IN_log2FC)]));
  const limit=figureNumber('heatmapLimit',maxEffect,.01,100);
  const parts=[],t=(x,y,s,a='')=>'<text x="'+x+'" y="'+y+'" '+a+'>'+esc(s)+'</text>';
  const textBlock=(y,s)=>{const lines=figureLines(s,width-2*margin,fs);parts.push(...lines.map((l,i)=>t(margin,y+i*lh,l)));return y+lines.length*lh;};
  parts.push(t(margin,23,'CA1–interneuron candidates','font-size="'+(fs+3)+'" font-weight="700"'));
  parts.push(t(width-margin,23,'cKO / WT RNA','text-anchor="end"'));
  const heads=[['Superficial CA1','C2 + C3'],['Deep CA1','C1 + C5'],['IN C1','PV-associated'],['IN C6','SST parent']];
  heads.forEach(([a,b],j)=>parts.push(t(xCol[j]+dx/2,49,a,'text-anchor="middle" font-weight="600"'),t(xCol[j]+dx/2,49+lh,b,'text-anchor="middle"')));
  parts.push(t(xArrow+arrowWidth/2,49,'Direction','text-anchor="middle" font-size="12"'),t(xArrow+arrowWidth/2,49+lh,'CA1 | IN','text-anchor="middle" font-size="12"'));
  const top=Math.ceil(49+lh+12);
  const statusName={direct:'D',screen:'S',indirect:'I',unverified:'U'};
  rows.forEach((p,i)=>{
    const yy=top+i*dy,cy=yy+dy/2,direction=heatmapMolecularDirection(p),c=heatmapColor(p),code=statusName[p.binding_status];
    parts.push('<g class="binding-heatmap-row poster-binding-row" tabindex="0" data-row="'+(i+1)+'" data-key="'+esc(ribbonKey(p))+'" data-binding="'+p.binding_status+'" data-molecular-direction="'+direction+'">');
    parts.push('<title>'+esc(p.corrected_pair+' | '+pop(p.CA1_sublayer)+' '+p.CA1_gene+' '+plus(p.CA1_log2FC)+' | '+pop(p.IN_cluster)+' '+p.IN_gene+' '+plus(p.IN_log2FC)+' | '+p.binding_verdict+' | Molecular direction only; '+p.synaptic_direction+' | '+p.contact_validation)+'</title>');
    bindingHeatmapPopulations.forEach(([id],j)=>{
      const ca=id===p.CA1_sublayer,inh=id===p.IN_cluster,active=ca||inh,g=ca?p.CA1_gene:inh?p.IN_gene:'',n=ca?p.CA1_log2FC:inh?p.IN_log2FC:null;
      const role=active?posterProteinRole(p,ca?'CA1':'IN'):'';
      const intensity=active?Math.min(1,Math.abs(n)/limit):0,color=active?blend(n<0?value('low'):value('high'),intensity):'#f2f4f3';
      parts.push('<g class="heatmap-rna-cell" data-population="'+id+'" data-gene="'+g+'" data-log2fc="'+(active?n:'')+'" data-protein-role="'+role+'">');
      if(!dot){
        parts.push('<rect x="'+(xCol[j]+1)+'" y="'+(yy+1)+'" width="'+(dx-2)+'" height="'+(dy-2)+'" rx="2" fill="'+color+'"/>');
        const channels=(color.match(/\d+/g)||[]).map(Number),dark=active&&channels.length===3&&(.2126*channels[0]+.7152*channels[1]+.0722*channels[2])<137;
        parts.push(t(xCol[j]+dx/2,cy+fs*.35,active?label(g,n,role):'—','text-anchor="middle" font-weight="'+(active?'600':'400')+'" fill="'+(dark?'white':active?'#213b43':'#7b898b')+'"'));
      }else if(active){
        const r=maxRadius*Math.sqrt(Math.abs(n)/maxEffect);
        parts.push('<circle class="poster-rna-dot" data-log2fc="'+n+'" cx="'+(xCol[j]+maxRadius+5)+'" cy="'+cy+'" r="'+r+'" fill="'+color+'" stroke="'+(n<0?value('low'):value('high'))+'" stroke-width=".7"/>');
        parts.push(t(xCol[j]+2*maxRadius+11,cy+fs*.35,label(g,n,role),'font-weight="600"'));
      }else parts.push(t(xCol[j]+dx/2,cy+fs*.35,'—','text-anchor="middle" fill="#7b898b"'));
      parts.push('</g>');
    });
    const a=xArrow+20,b=xArrow+arrowWidth-7,tip=Math.max(4,fs*.34),line=figureNumber('ribbonWidth',80,35,100)/45;
    parts.push(t(xArrow+9,cy+fs*.35,code,'text-anchor="middle" font-weight="600" fill="#213b43"'));
    parts.push('<g class="molecular-arrow" data-direction="'+direction+'"><path d="M'+a+' '+cy+'H'+b+'" fill="none" stroke="'+c+'" stroke-width="'+line+'"'+(p.binding_status!=='direct'?' stroke-dasharray="3 2"':'')+'/>');
    if(['both','left'].includes(direction))parts.push('<path class="heatmap-arrowhead" data-end="left" d="M'+a+' '+cy+'l'+tip*1.7+' '+(-tip)+'v'+tip*2+'z" fill="'+c+'"/>');
    if(['both','right'].includes(direction))parts.push('<path class="heatmap-arrowhead" data-end="right" d="M'+b+' '+cy+'l'+(-tip*1.7)+' '+(-tip)+'v'+tip*2+'z" fill="'+c+'"/>');
    parts.push('</g></g>');
  });
  let y=top+rows.length*dy;
  if($('heatmapBoundary')?.checked)parts.push('<rect x="'+margin+'" y="'+top+'" width="'+(width-2*margin)+'" height="'+rows.length*dy+'" fill="none" stroke="#a9b9ba" stroke-width=".75"/>');
  if(!rows.length){parts.push(t(margin,y+lh,'No rows match the current filters.'));y+=lh+8;}
  y+=lh+7;
  // One shared signed scale. Exact fold changes remain in the cell metadata / TSV.
  const sw=72,sx=margin+20;
  for(let k=0;k<16;k++){
    const n=(k/15*2-1)*limit;
    parts.push('<rect x="'+(sx+k*sw/16)+'" y="'+(y-fs+1)+'" width="'+(sw/16+.1)+'" height="'+fs+'" fill="'+blend(n<0?value('low'):value('high'),Math.abs(n)/limit)+'"/>');
  }
  parts.push(t(margin,y,'−','font-weight="600"'),t(sx+sw+6,y,'+','font-weight="600"'),t(sx+sw+25,y,'log₂(cKO/WT), ±'+fmt(limit)));
  if(dot){
    if(width<560)y+=lh+6;
    const sizes=[maxEffect/3,maxEffect*2/3],start=width<560?margin+40:width-margin-205;
    parts.push(t(start-5,y,'Area','text-anchor="end"'));
    sizes.forEach((v,i)=>{const xx=start+12+i*66;parts.push('<circle class="poster-size-legend" cx="'+xx+'" cy="'+(y-fs*.3)+'" r="'+maxRadius*Math.sqrt(v/maxEffect)+'" fill="#87999d"/>',t(xx+maxRadius+5,y,v.toFixed(2)));});
    parts.push(t(width-margin,y,'|log₂FC|','text-anchor="end"'));
  }
  y+=lh+7;y=textBlock(y,'↑ higher / ↓ lower in cKO · — not an endpoint in this row');
  y=textBlock(y,'D direct · S screen · I indirect · U unverified binding');
  if(roles){
    y=textBlock(y,'L ligand · R receptor · T binding target · A adhesion partner · ? unresolved role');
    y=textBlock(y,'U / I do not establish direct ligand–receptor binding.');
  }
  y=textBlock(y,'→ ligand to receptor/target · ↔ adhesion; not synaptic flow.');
  y+=10;
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+Math.ceil(y)+'" viewBox="0 0 '+width+' '+Math.ceil(y)+'" role="img" aria-label="Poster CA1–interneuron '+(dot?'RNA dotplot':'RNA heatmap')+' with molecular directions and binding evidence"><metadata>'+esc(JSON.stringify({layout:'poster',style:dot?'dot':'heatmap',metric:'RNA log2(cKO/WT)',dot_area:dot?'proportional to abs(log2FC); maximum radius corresponds to '+maxEffect:null,arrows:'reviewed molecular direction; not synaptic transmission',contact_validation:'All local P60 contacts remain predictions',rows:rows.length}))+'</metadata><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" font-size="'+fs+'" fill="#213b43">'+parts.join('')+'</g></svg>';
}
