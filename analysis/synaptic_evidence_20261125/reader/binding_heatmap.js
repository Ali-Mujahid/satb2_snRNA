'use strict';
// Render the archived rows without inferring contact, inhibition or binding strength.
const bindingHeatmapPopulations=[
  ['CA1_Superficial','Superficial','C2 + C3'],['CA1_Deep','Deep','C1 + C5'],
  ['IN_C1','IN C1','PV-associated'],['IN_C6','IN C6','SST parent']
];
function heatmapMolecularDirection(p){
  if(p.molecular_mode==='adhesion')return 'both';
  if(p.molecular_mode!=='signal')return 'none';
  return p.corrected_source.startsWith('CA1')?'right':'left';
}
function heatmapSynapticDirection(p){
  if(!p.synaptic_source)return 'none';
  return p.synaptic_source.startsWith('CA1')?'right':'left';
}
function heatmapColor(p){
  if(['unverified','indirect'].includes(p.binding_status))return value('uncertainColor')||'#7f8b90';
  if(p.binding_status==='screen')return value('screenColor')||'#9b742c';
  return value(p.corrected_source.startsWith('CA1')?'caColor':'inColor');
}
function bindingHeatmap(rows){
  return value('heatmapLayout')==='full'?auditBindingHeatmap(rows):posterBindingFigure(rows);
}
function auditBindingHeatmap(rows){
  const fs=figureNumber('fontsize',13,12,24),lh=fs*1.25,margin=16;
  const width=Math.max(figureNumber('heatmapWidth',1120,820,1800),Math.ceil(fs*60+2*margin));
  const values=$('heatmapValues')?.checked!==false,key=$('heatmapKey')?.checked!==false;
  const populationWidth=(width-2*margin)*.45,pairWidth=(width-2*margin)*.145;
  const statusWidth=(width-2*margin)*.083,molecularWidth=(width-2*margin)*.085;
  const synapticWidth=(width-2*margin)*.085,locWidth=((width-2*margin)-populationWidth-pairWidth-statusWidth-molecularWidth-synapticWidth)/2;
  const dx=populationWidth/4,xPop=margin+pairWidth,xStatus=xPop+populationWidth;
  const xMol=xStatus+statusWidth,xSyn=xMol+molecularWidth,xCaLoc=xSyn+synapticWidth,xInLoc=xCaLoc+locWidth;
  const labelFor=(g,n)=>g+(n>0?' ↑':n<0?' ↓':' =')+(values?' '+plus(n):'');
  const neededLines=Math.max(1,...rows.map((p,i)=>figureLines((i+1)+'. '+p.corrected_pair,pairWidth-10,fs).length),...rows.flatMap(p=>[[p.CA1_gene,p.CA1_log2FC],[p.IN_gene,p.IN_log2FC]].map(([g,n])=>figureLines(labelFor(g,n),dx-8,fs).length)));
  const dy=Math.max(figureNumber('heatmapRowHeight',30,24,80),Math.ceil(neededLines*lh+8));
  const limit=figureNumber('heatmapLimit',Math.max(.01,...rows.flatMap(p=>[Math.abs(p.CA1_log2FC),Math.abs(p.IN_log2FC)])),.01,100);
  const locations=[...new Set(rows.flatMap(p=>[p.CA1_gene,p.IN_gene]))].sort();
  const locationCodes=new Map(locations.map((g,i)=>[g,i+1]));
  const parts=[],t=(x,y,s,a='')=>'<text x="'+x+'" y="'+y+'" '+a+'>'+esc(s)+'</text>';
  const block=(x,y,lines,a='')=>lines.map((s,i)=>t(x,y+i*lh,s,a)).join('');
  let y=25;
  parts.push(t(margin,y,'CA1–interneuron RNA, binding and compartments','font-size="'+(fs+5)+'" font-weight="700"'));
  y+=fs+9;
  const subtitle=rows.length+' archived rows · RNA log₂(cKO/WT) · molecular interaction ≠ synaptic transmission';
  const subLines=figureLines(subtitle,width-2*margin,fs);parts.push(block(margin,y,subLines));y+=subLines.length*lh+7;
  parts.push(t(margin,y,'Gene pair','font-weight="700"'));
  parts.push(t(xPop+populationWidth/2,y,'cKO/WT RNA change','text-anchor="middle" font-weight="700"'));
  parts.push(t(xStatus+statusWidth/2,y,'Binding','text-anchor="middle" font-weight="700"'));
  const header=(x,w,label)=>t(x+w/2,y,label,'text-anchor="middle" font-weight="700" font-size="'+Math.min(fs,Math.max(12,(w-12)/(label.length*.6)))+'"');
  parts.push(header(xMol,molecularWidth,'Molecular'),header(xSyn,synapticWidth,'Pre → post'),header(xCaLoc,locWidth,'CA1 loc.'),header(xInLoc,locWidth,'IN loc.'));
  y+=lh+2;
  bindingHeatmapPopulations.forEach(([id,label,sub],j)=>{
    parts.push(t(xPop+(j+.5)*dx,y,label,'text-anchor="middle" font-weight="600"'),t(xPop+(j+.5)*dx,y+lh,sub,'text-anchor="middle"'));
  });
  parts.push(t(xMol+molecularWidth/2,y+lh,'CA1 | IN','text-anchor="middle"'),t(xSyn+synapticWidth/2,y+lh,'predicted','text-anchor="middle"'));
  y+=lh*2+8;const top=y;
  function arrow(x,cy,w,direction,color,id,dashed){
    const pad=11,a=x+pad,b=x+w-pad,tip=Math.max(4,fs*.38);
    let s='<path d="M'+a+' '+cy+'H'+b+'" stroke="'+color+'" stroke-width="'+Math.max(1,Number(value('ribbonWidth')||80)/45)+'"'+(dashed?' stroke-dasharray="4 3"':'')+'/>';
    if(['both','left'].includes(direction))s+='<path class="heatmap-arrowhead" data-end="left" d="M'+a+' '+cy+'l'+(tip*1.7)+' '+(-tip)+'v'+(tip*2)+'z" fill="'+color+'"/>';
    if(['both','right'].includes(direction))s+='<path class="heatmap-arrowhead" data-end="right" d="M'+b+' '+cy+'l'+(-tip*1.7)+' '+(-tip)+'v'+(tip*2)+'z" fill="'+color+'"/>';
    return '<g class="'+id+'" data-direction="'+direction+'">'+s+'</g>';
  }
  rows.forEach((p,i)=>{
    const yy=top+i*dy,cy=yy+dy/2,mol=heatmapMolecularDirection(p),syn=heatmapSynapticDirection(p);
    const label=(i+1)+'. '+p.corrected_pair,labelLines=figureLines(label,pairWidth-10,fs);
    const ca=p.CA1_gene,inh=p.IN_gene,c=heatmapColor(p);
    parts.push('<g class="binding-heatmap-row" tabindex="0" data-key="'+esc(ribbonKey(p))+'" data-binding="'+p.binding_status+'" data-molecular-direction="'+mol+'" data-synaptic-direction="'+syn+'">');
    parts.push('<title>'+esc(p.corrected_pair+' | '+pop(p.CA1_sublayer)+' '+ca+' '+plus(p.CA1_log2FC)+' | '+pop(p.IN_cluster)+' '+inh+' '+plus(p.IN_log2FC)+' | '+p.binding_verdict+' | '+p.synaptic_direction+' | '+ca+': '+p.CA1_compartment+' | '+inh+': '+p.IN_compartment+' | '+p.contact_validation)+'</title>');
    if(i%2===0)parts.push('<rect x="'+margin+'" y="'+yy+'" width="'+(width-2*margin)+'" height="'+dy+'" fill="#fafbfa"/>');
    parts.push(block(margin,cy-(labelLines.length-1)*lh/2+fs*.35,labelLines,'font-weight="600"'));
    bindingHeatmapPopulations.forEach(([id],j)=>{
      const caEnd=id===p.CA1_sublayer,inEnd=id===p.IN_cluster,active=caEnd||inEnd;
      const n=caEnd?p.CA1_log2FC:inEnd?p.IN_log2FC:null,gene=caEnd?ca:inh;
      const color=active?blend(n<0?value('low'):value('high'),Math.min(1,Math.abs(n)/limit)):'#f2f4f3';
      const channels=(color.match(/\d+/g)||[]).map(Number),light=active&&channels.length===3&&(.2126*channels[0]+.7152*channels[1]+.0722*channels[2])<137;
      const tx=xPop+(j+.5)*dx;
      parts.push('<g class="heatmap-rna-cell" data-population="'+id+'" data-gene="'+(active?gene:'')+'" data-log2fc="'+(active?n:'')+'"><rect x="'+(xPop+j*dx+1)+'" y="'+(yy+1)+'" width="'+(dx-2)+'" height="'+(dy-2)+'" fill="'+color+'"/>');
      const cellLines=active?figureLines(labelFor(gene,n),dx-8,fs):['—'];
      parts.push(block(tx,cy-(cellLines.length-1)*lh/2+fs*.35,cellLines,'text-anchor="middle" fill="'+(light?'white':active?'#213b43':'#7b898b')+'" font-weight="'+(active?'600':'400')+'"'));
      parts.push('</g>');
    });
    const status={direct:'Direct',screen:'Screen',indirect:'Indirect',unverified:'Unverified'}[p.binding_status];
    parts.push(t(xStatus+statusWidth/2,cy+fs*.35,status,'text-anchor="middle"'+(p.binding_status==='unverified'?' font-weight="700"':'')));
    parts.push(arrow(xMol,cy,molecularWidth,mol,c,'molecular-arrow',p.binding_status!=='direct'||mol==='none'));
    if(syn==='none')parts.push(t(xSyn+synapticWidth/2,cy+fs*.35,'?','text-anchor="middle"'));
    else parts.push(arrow(xSyn,cy-4,synapticWidth,syn,c,'synaptic-arrow',false),t(xSyn+synapticWidth/2,cy+lh-2,'Exc.','text-anchor="middle"'));
    parts.push(t(xCaLoc+locWidth/2,cy+fs*.35,String(locationCodes.get(ca)),'text-anchor="middle"'),t(xInLoc+locWidth/2,cy+fs*.35,String(locationCodes.get(inh)),'text-anchor="middle"'));
    parts.push('<path d="M'+margin+' '+(yy+dy)+'H'+(width-margin)+'" stroke="#e3e8e6" stroke-width=".5"/>','</g>');
  });
  y=top+rows.length*dy;
  if($('heatmapBoundary')?.checked)parts.push('<rect x="'+margin+'" y="'+top+'" width="'+(width-2*margin)+'" height="'+(rows.length*dy)+'" fill="none" stroke="#a9b9ba" stroke-width=".75"/>');
  if(!rows.length){parts.push(t(margin,y+fs+5,'No rows match the current filters.'));y+=fs+25;}
  y+=fs+16;
  const legend='RNA: ↑ higher / ↓ lower in cKO. — not an endpoint in this row. Color limits: −'+fmt(limit)+' to +'+fmt(limit)+'.';
  const legendLines=figureLines(legend,width-2*margin,fs);parts.push(block(margin,y,legendLines));y+=legendLines.length*lh+5;
  const directionLegend='Molecular: single tip = receptor end; double tips = adhesion partners; dashed = screen, indirect or unverified. Pre → post: ? unresolved; Exc. = predicted excitatory orientation.';
  const dirLines=figureLines(directionLegend,width-2*margin,fs);parts.push(block(margin,y,dirLines));y+=dirLines.length*lh+8;
  if(key&&locations.length){
    parts.push(t(margin,y,'Compartment key · published protein locations','font-weight="700"'));y+=lh+4;
    const nc=width<1000?3:4,cw=(width-2*margin)/nc;
    const chunks=Array.from({length:nc},()=>[]);
    locations.forEach((g,i)=>chunks[Math.floor(i/Math.ceil(locations.length/nc))].push(g));
    let lastY=y;
    chunks.forEach((genes,j)=>{let ly=y;genes.forEach(g=>{
      const lines=figureLines(locationCodes.get(g)+'. '+g+': '+shortLocations[g],cw-14,fs);
      parts.push('<g class="heatmap-compartment-key" data-gene="'+g+'">'+block(margin+j*cw,ly,lines)+'</g>');ly+=lines.length*lh+3;
    });lastY=Math.max(lastY,ly);});y=lastY+5;
  }
  const footer='Protein locations do not validate local P60 contacts. Reciprocal NRXN1–NLGN1 rows represent the same proposed excitatory orientation. SLIT2–DCC denotes indirect SLIT/ROBO–netrin/DCC crosstalk. APP–GRM7 and PENK–GRM7 direct binding requires validation.';
  const footLines=figureLines(footer,width-2*margin,fs);parts.push(block(margin,y,footLines));y+=footLines.length*lh+12;
  const height=Math.ceil(y);
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+width+' '+height+'" role="img" aria-label="Compact CA1–interneuron RNA heatmap with reviewed molecular arrows, predicted synaptic direction, binding evidence and compartments"><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" font-size="'+fs+'" fill="#213b43">'+parts.join('')+'</g></svg>';
}
