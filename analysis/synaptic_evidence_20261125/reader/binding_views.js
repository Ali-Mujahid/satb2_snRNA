'use strict';
const bindingStatusLabels={direct:'Direct binding',screen:'Binding screen',indirect:'Indirect crosstalk',unverified:'UNVERIFIED binding'};
function arrowCaption(){return {molecular:'Reviewed molecular interaction',synaptic:'Predicted synaptic transmission',resource:'Archived LIANA convention'}[value('arrowMode')];}
function arrowMeaning(){
  return {
    molecular:'Single tip = molecular receptor end; double tips = adhesion partners. Synaptic transmission direction is a separate annotation.',
    synaptic:'Tips show a predicted presynaptic-to-postsynaptic direction. Tip-free links have unresolved synaptic orientation.',
    resource:'Tips retain the archived ligand-to-receptor convention. This convention alone does not assign pre- or postsynaptic location.'
  }[value('arrowMode')];
}
function connectionMode(p){
  const mode=value('arrowMode');
  if(mode==='resource')return 'forward';
  if(mode==='synaptic'){
    if(!p.synaptic_source)return 'none';
    return p.synaptic_source===p.source?'forward':'reverse';
  }
  return p.molecular_mode==='adhesion'?'both':p.molecular_mode==='signal'?'forward':'none';
}
function reviewColor(p,caColor,inColor){
  if(['unverified','indirect'].includes(p.binding_status))return value('uncertainColor')||'#7f8b90';
  if(p.binding_status==='screen')return value('screenColor')||'#9b742c';
  return (value('arrowMode')==='resource'?p.source:p.corrected_source).startsWith('CA1')?caColor:inColor;
}
function renderBindingAudit(rows,audit){
  $('auditBox').hidden=!isPairView(view);
  if(!isPairView(view))return;
  const keys=new Set(rows.map(p=>[p.ligand,p.receptor].sort().join('|')));
  const selected=audit.pairs.filter(a=>keys.has([...a.genes].sort().join('|')));
  const counts=Object.keys(bindingStatusLabels).map(k=>rows.filter(p=>p.binding_status===k).length);
  $('auditCounts').textContent=rows.length+' archived population rows · '+selected.length+' molecular pairs · '+counts[0]+' direct-binding rows · '+counts[1]+' screen-supported · '+counts[2]+' indirect · '+counts[3]+' unverified. Reviewed '+audit.review_date+'.';
  $('auditCards').innerHTML=selected.map(a=>{
    const examples=rows.filter(p=>[p.ligand,p.receptor].sort().join('|')===[...a.genes].sort().join('|'));
    const p=examples[0];
    return '<article class="audit-card '+esc(a.status)+'"><h3>'+esc(a.genes.join(' / '))+'</h3><p class="audit-status">'+esc(a.title)+'</p><p>'+esc(a.assay)+'</p><dl><dt>CA1 '+esc(p.CA1_gene)+'</dt><dd>'+esc(p.CA1_compartment)+'</dd><dt>'+esc(pop(p.IN_cluster))+' '+esc(p.IN_gene)+'</dt><dd>'+esc(p.IN_compartment)+'</dd><dt>Synaptic direction</dt><dd>'+esc(p.synaptic_direction)+'</dd><dt>Fragment and isoform</dt><dd>'+esc(a.molecular_form)+'</dd></dl><p>'+esc(a.interpretation)+'</p><details><summary>Experimental context and sources</summary><p>'+esc(a.experimental_context)+'</p>'+a.references.map(r=>'<p><a href="'+esc(r.url)+'" target="_blank" rel="noopener">'+esc(r.label)+'</a></p>').join('')+'</details></article>';
  }).join('');
}
const shortLocations={
  Nrxn1:'Presynaptic axon membrane',Nlgn1:'Postsynaptic excitatory membrane',
  Grm7:'Presynaptic release-site receptor',Penk:'Secreted, processed enkephalins',
  App:'Axonal / dendritic membrane; cleavage',Cntn3:'GPI cell surface; pre/post unresolved',Ptprg:'Cell surface; pre/post unresolved',
  Slit1:'Secreted extracellular cue',Slit2:'Secreted cue; cleavage matters',
  Robo1:'Cell surface; local compartment unresolved',Dcc:'Netrin receptor; local side unresolved',
  Plxna1:'Cell-surface receptor for SLIT-C',Ptn:'Secreted / extracellular matrix',
  Ptprz1:'Membrane receptor / soluble phosphacan',Fstl5:'Secreted extracellular protein',Cntn5:'GPI cell-surface adhesion protein'
};
// Width changes reflow text; they never scale the requested font size.
function figureLines(message,width,fontSize){
  const measure=s=>Array.from(s).reduce((n,c)=>n+(/[ilI.,:;'!| ]/.test(c)?.29:/[MW@%]/.test(c)?.9:/[A-Z0-9]/.test(c)?.67:.56)*fontSize,0);
  const lines=[];let line='';
  for(const word of String(message??'').split(/\s+/)){
    if(line&&measure(line+' '+word)>width){lines.push(line);line=word;}else line+=(line?' ':'')+word;
  }
  if(line)lines.push(line);
  return lines;
}
function figureNumber(id,fallback,min,max){
  const n=Number(value(id));return Number.isFinite(n)&&n>0?Math.max(min,Math.min(max,n)):fallback;
}
function bindingFigure(rows){
  const fs=figureNumber('fontsize',13,12,24),width=figureNumber('bindingWidth',1180,620,1600);
  const minRow=figureNumber('bindingRowHeight',110,64,160),gap=18,margin=18,lineHeight=fs*1.3;
  const side=(width-2*margin)*.285,centerWidth=width-2*margin-2*side-2*gap;
  const left=margin,right=width-margin-side,middle=width/2,centerLeft=margin+side+gap;
  const text=(x,y,s,attrs='')=>'<text x="'+x+'" y="'+y+'" '+attrs+'>'+esc(s)+'</text>';
  const block=(x,y,lines,attrs='')=>lines.map((s,i)=>text(x,y+i*lineHeight,s,attrs)).join('');
  const caColor=value('caColor'),inColor=value('inColor');
  const parts=[];let y=fs+12;
  const title=figureLines('CA1–interneuron binding and compartment audit',width-2*margin,fs+6);
  parts.push(title.map((s,i)=>text(margin,y+i*(fs+6)*1.25,s,'font-size="'+(fs+6)+'" font-weight="700"')).join(''));
  y+=(title.length-1)*(fs+6)*1.25+fs+13;
  for(const message of [rows.length+' archived rows · '+arrowCaption()+' · protein locations from published studies',arrowMeaning()]){
    const lines=figureLines(message,width-2*margin,fs);parts.push(block(margin,y,lines));y+=lines.length*lineHeight+8;
  }
  y+=fs+2;
  const leftHeading=figureLines('CA1 sublayer and protein',side,fs),rightHeading=figureLines('Interneuron and protein',side,fs);
  parts.push(block(left,y,leftHeading,'font-weight="700"'),block(right,y,rightHeading,'font-weight="700"'));y+=(Math.max(leftHeading.length,rightHeading.length)-1)*lineHeight+16;
  rows.forEach((p,i)=>{
    const caSource=p.source.startsWith('CA1'),ca=caSource?p.ligand:p.receptor,inh=caSource?p.receptor:p.ligand;
    const leftPop=caSource?p.source:p.target,rightPop=caSource?p.target:p.source;
    const c=reviewColor(p,caColor,inColor),mode=connectionMode(p);
    const rightTip=mode==='both'||(mode==='forward'&&caSource)||(mode==='reverse'&&!caSource);
    const leftTip=mode==='both'||(mode==='forward'&&!caSource)||(mode==='reverse'&&caSource);
    const leftLines=figureLines(shortLocations[ca],side,fs),rightLines=figureLines(shortLocations[inh],side,fs);
    const statusLines=figureLines(bindingStatusLabels[p.binding_status],centerWidth,fs);
    const pairLines=figureLines(value('arrowMode')==='synaptic'?p.synaptic_direction:value('arrowMode')==='resource'?p.ligand+' → '+p.receptor+' (archived)':p.corrected_pair,centerWidth,fs);
    const note=p.binding_status==='unverified'?'Direct partner relationship requires validation':p.binding_status==='indirect'?'SLIT/ROBO and netrin/DCC pathway crosstalk':'';
    const noteLines=figureLines(note,centerWidth,fs);
    const statusY=y+fs+3,arrowY=statusY+(statusLines.length-1)*lineHeight+fs+5;
    const pairY=arrowY+fs+5,noteY=pairY+pairLines.length*lineHeight+2;
    const geneY=y+2*fs+7,locationY=geneY+fs+4;
    const endpointBottom=locationY+(Math.max(leftLines.length,rightLines.length)-1)*lineHeight;
    const centerBottom=noteLines.length?noteY+(noteLines.length-1)*lineHeight:pairY+(pairLines.length-1)*lineHeight;
    const rowHeight=Math.max(minRow,Math.ceil(Math.max(endpointBottom,centerBottom)-y+10));
    if(i%2===0)parts.push('<rect x="8" y="'+(y-2)+'" width="'+(width-16)+'" height="'+(rowHeight-3)+'" fill="#f3f6f5"/>');
    parts.push('<g class="binding-row" data-key="'+esc(ribbonKey(p))+'" data-row-height="'+rowHeight+'">');
    parts.push(text(left,y+fs+3,pop(leftPop)),text(left,geneY,ca+((caSource?p.ligand_log2FC:p.receptor_log2FC)>0?' ↑':' ↓'),'font-size="'+(fs+2)+'" font-weight="700"'),block(left,locationY,leftLines));
    parts.push(text(right,y+fs+3,pop(rightPop)),text(right,geneY,inh+((caSource?p.receptor_log2FC:p.ligand_log2FC)>0?' ↑':' ↓'),'font-size="'+(fs+2)+'" font-weight="700"'),block(right,locationY,rightLines));
    parts.push(block(middle,statusY,statusLines,'text-anchor="middle" font-weight="700"'));
    // Explicit marker colors also work when SVGs are opened outside a browser.
    const marker='binding-tip-'+i;
    parts.push('<defs><marker id="'+marker+'" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto-start-reverse"><path d="M0 0 L8 4 L0 8z" fill="'+c+'"/></marker></defs>');
    parts.push('<path d="M'+(centerLeft+12)+' '+arrowY+'H'+(centerLeft+centerWidth-12)+'" fill="none" stroke="'+c+'" stroke-width="'+(Number(value('ribbonWidth'))/35)+'"'+(p.binding_status!=='direct'||mode==='none'?' stroke-dasharray="7 5"':'')+(leftTip?' marker-start="url(#'+marker+')"':'')+(rightTip?' marker-end="url(#'+marker+')"':'')+'/>');
    parts.push(block(middle,pairY,pairLines,'text-anchor="middle"'),block(middle,noteY,noteLines,'text-anchor="middle"'),'</g>');
    y+=rowHeight;
  });
  if(!rows.length){parts.push(text(margin,y+fs+6,'No rows match the current filters.'));y+=fs+26;}
  const footer=figureLines('↑ / ↓ = cKO RNA versus WT. Reciprocal NRXN1–NLGN1 entries describe the same proposed excitatory orientation. All local contacts are predictions.',width-2*margin,fs);
  parts.push(block(margin,y+fs+10,footer));
  const height=Math.ceil(y+fs+10+(footer.length-1)*lineHeight+14);
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+width+' '+height+'" role="img" aria-label="Binding evidence and reviewed synaptic roles"><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" font-size="'+fs+'" fill="#213b43">'+parts.join('')+'</g></svg>';
}
