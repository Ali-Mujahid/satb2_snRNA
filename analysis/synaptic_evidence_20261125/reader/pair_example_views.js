'use strict';
const examplePopulations=[
  {id:'CA1_Superficial',name:'CA1 superficial',short:'CA1 S',sub:'C2 + C3',color:'exampleSupColor',fallback:'#e84a65'},
  {id:'CA1_Deep',name:'CA1 deep',short:'CA1 D',sub:'C1 + C5',color:'exampleDeepColor',fallback:'#3985b5'},
  {id:'IN_C1',name:'IN C1',short:'IN C1',sub:'PV-associated',color:'exampleC1Color',fallback:'#e94c00'},
  {id:'IN_C6',name:'IN C6',short:'IN C6',sub:'SST parent',color:'exampleC6Color',fallback:'#00a681'}
];
const exampleStatus={direct:'D',screen:'S',indirect:'I',unverified:'U'};
const exampleText=(x,y,s,a='')=>'<text x="'+x+'" y="'+y+'" '+a+'>'+esc(s)+'</text>';
function exampleTextWidth(s,fs){return Array.from(s).reduce((n,c)=>n+(/[ilI.,:;'!| ]/.test(c)?.29:/[MW@%]/.test(c)?.9:/[A-Z0-9]/.test(c)?.67:.56)*fs,0);}
function exampleBlock(parts,x,y,s,width,fs){const lines=figureLines(s,width,fs);parts.push(...lines.map((l,i)=>exampleText(x,y+i*fs*1.25,l)));return y+lines.length*fs*1.25;}
function exampleLimit(rows){return figureNumber('exampleLimit',Math.max(.01,...rows.flatMap(p=>[Math.abs(p.CA1_log2FC),Math.abs(p.IN_log2FC)])),.01,100);}
function exampleRnaColor(n,limit){return blend(n<0?value('low'):value('high'),Math.min(1,Math.abs(n)/limit));}
function exampleSvg(width,height,fs,title,parts,metadata={}){
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+Math.ceil(height)+'" viewBox="0 0 '+width+' '+Math.ceil(height)+'" role="img" aria-label="'+esc(title)+'"><metadata>'+esc(JSON.stringify(metadata))+'</metadata><rect width="100%" height="100%" fill="white"/><g font-family="Arial, sans-serif" font-size="'+fs+'" fill="#213b43">'+parts.join('')+'</g></svg>';
}
// Duplicate reciprocal resource records share a glyph only when every plotted value agrees.
function exampleCanonicalCells(rows){
  const cells=new Map();
  for(const p of rows){
    const key=[p.corrected_pair,p.corrected_source,p.corrected_target,p.CA1_log2FC,p.IN_log2FC,p.magnitude_rank,p.binding_status].join('|');
    if(!cells.has(key))cells.set(key,{pair:p.corrected_pair,source:p.corrected_source,target:p.corrected_target,rows:[]});
    cells.get(key).rows.push(p);
  }
  return [...cells.values()];
}
function sourceTargetDotFigure(rows){
  const fs=figureNumber('fontsize',13,12,24),margin=16,parts=[];
  const metric=value('sourceDotMetric')||'CA1',rank=metric==='rank',limit=exampleLimit(rows);
  const selectedSource=value('sourceDotSource')||'IN_C6';
  const sources=[examplePopulations.find(p=>p.id===selectedSource)||examplePopulations[3]];
  const pairs=[...new Set(rows.map(p=>p.corrected_pair))],allCells=exampleCanonicalCells(rows),cells=allCells.filter(c=>sources.some(s=>s.id===c.source));
  const rowLabels=pairs.map(pair=>{
    const active=cells.filter(c=>c.pair===pair),signs=[...new Set(active.map(c=>Math.sign(metric==='IN'?c.rows[0].IN_log2FC:c.rows[0].CA1_log2FC)))];
    const arrow=rank||!signs.length?'':signs.length>1?' ±':signs[0]>0?' ↑':signs[0]<0?' ↓':' =';
    return pair+' ['+exampleStatus[rows.find(p=>p.corrected_pair===pair).binding_status]+']'+arrow;
  });
  const left=Math.ceil(Math.max(150,...rowLabels.map(s=>exampleTextWidth(s,fs)+margin+12)));
  const gap=12,right=118,facetMin=Math.max(4*Math.max(20,fs*1.7),...examplePopulations.map(p=>exampleTextWidth(p.name,fs)+16));
  const minimum=left+right+(sources.length-1)*gap+sources.length*facetMin;
  const width=Math.ceil(Math.max(figureNumber('sourceDotWidth',480,420,2000),minimum));
  const fw=(width-left-right-(sources.length-1)*gap)/sources.length,dx=fw/4;
  const radius=figureNumber('sourceDotRadius',5.5,2,12),dy=Math.max(figureNumber('sourceDotRowHeight',27,22,70),fs*1.4+5,radius*2+5);
  const title='CA1–interneuron interaction dotplot',titleLines=figureLines(title,width-2*margin,fs+4),titleStep=(fs+4)*1.25;
  parts.push(...titleLines.map((s,i)=>exampleText(margin,fs+11+i*titleStep,s,'font-size="'+(fs+4)+'" font-weight="700"')));
  const titleBottom=fs+11+(titleLines.length-1)*titleStep;
  const headerTop=titleBottom+(sources.length>1?34:20),headerHeight=fs+26,top=headerTop+headerHeight,bottom=top+pairs.length*dy;
  if(sources.length>1)parts.push(exampleText(left+(width-left-right)/2,headerTop-10,'Source / first binding partner','text-anchor="middle" font-weight="600"'));
  sources.forEach((source,s)=>{
    const x=left+s*(fw+gap);
    parts.push('<rect class="source-panel-header" data-source="'+source.id+'" x="'+x+'" y="'+headerTop+'" width="'+fw+'" height="'+headerHeight+'" fill="white" stroke="#9ca6a8" stroke-width=".8"/>',exampleText(x+fw/2,headerTop+fs+3,source.name,'text-anchor="middle" font-weight="600"'),exampleText(x+fw/2,headerTop+fs+19,source.sub,'text-anchor="middle" font-size="12"'));
    if($('sourceDotGrid')?.checked!==false){
      for(let j=0;j<4;j++)parts.push('<path class="source-target-gray-wire" d="M'+(x+(j+.5)*dx)+' '+top+'V'+bottom+'" stroke="#d5dada" stroke-width=".8"/>');
      for(let i=0;i<pairs.length;i++)parts.push('<path class="source-target-gray-wire" d="M'+x+' '+(top+(i+.5)*dy)+'H'+(x+fw)+'" stroke="#d5dada" stroke-width=".8"/>');
    }
    parts.push('<rect x="'+x+'" y="'+top+'" width="'+fw+'" height="'+pairs.length*dy+'" fill="none" stroke="#9ca6a8" stroke-width=".8"/>');
    if($('sourceDotWires')?.checked!==false)pairs.forEach((pair,i)=>{
      const retained=cells.filter(c=>c.pair===pair&&c.source===source.id&&['direct','screen'].includes(c.rows[0].binding_status));
      const xs=[...new Set(retained.map(c=>examplePopulations.findIndex(p=>p.id===c.target)))].filter(j=>j>=0).sort((a,b)=>a-b);
      for(let j=1;j<xs.length;j++)parts.push('<path class="source-target-colored-wire" data-pair="'+esc(pair)+'" data-source="'+source.id+'" d="M'+(x+(xs[j-1]+.5)*dx)+' '+(top+(i+.5)*dy)+'H'+(x+(xs[j]+.5)*dx)+'" stroke="'+(value('sourceWireColor')||'#187c78')+'" stroke-width="'+figureNumber('sourceWireWidth',1.8,.4,6)+'" fill="none"/>');
    });
    examplePopulations.forEach((target,j)=>{
      const xx=x+(j+.5)*dx;
      parts.push(exampleText(xx,bottom+9,target.short,'transform="rotate(-90 '+xx+' '+(bottom+9)+')" text-anchor="end" font-weight="600"'));
      pairs.forEach((pair,i)=>{
        const found=cells.filter(c=>c.pair===pair&&c.source===source.id&&c.target===target.id);
        if(!found.length&&$('sourceDotBackground')?.checked!==false)parts.push('<circle class="source-target-placeholder" cx="'+xx+'" cy="'+(top+(i+.5)*dy)+'" r="'+Math.min(3,radius*.55)+'" fill="#d4d8d8"/>');
        found.forEach((c,k)=>{
          const p=c.rows[0],n=rank?p.magnitude_rank:metric==='IN'?p.IN_log2FC:p.CA1_log2FC;
          const color=rank?blend(value('rankColor')||'#b32243',1-n):exampleRnaColor(n,limit);
          const xx2=xx+(k-(found.length-1)/2)*(radius*1.4),cy=top+(i+.5)*dy;
          const uncertain=['unverified','indirect'].includes(p.binding_status);
          parts.push('<g class="source-target-cell" data-pair="'+esc(pair)+'" data-source="'+source.id+'" data-target="'+target.id+'" data-records="'+c.rows.length+'" data-binding="'+p.binding_status+'" data-ca1-log2fc="'+p.CA1_log2FC+'" data-in-log2fc="'+p.IN_log2FC+'" data-native-rank="'+p.magnitude_rank+'">');
          parts.push('<title>'+esc(pair+' | '+pop(source.id)+' / '+pop(target.id)+' | CA1 '+plus(p.CA1_log2FC)+' | IN '+plus(p.IN_log2FC)+' | native magnitude rank '+p.magnitude_rank+' | '+p.binding_verdict+' | '+c.rows.length+' archived record(s); '+p.contact_validation)+'</title>');
          parts.push('<circle class="source-target-dot" cx="'+xx2+'" cy="'+cy+'" r="'+radius+'" fill="'+(uncertain?'#d5dada':color)+'" stroke="'+(uncertain?(value('uncertainColor')||'#7f8b90'):p.binding_status==='screen'?(value('screenColor')||'#9b742c'):color)+'" stroke-width="'+(uncertain||p.binding_status==='screen'?1.2:.5)+'"'+(uncertain?' stroke-dasharray="2 1.5"':'')+'/></g>');
        });
      });
    });
  });
  rowLabels.forEach((s,i)=>parts.push(exampleText(left-10,top+(i+.5)*dy+fs*.35,s,'text-anchor="end"')));
  const legendX=width-right+20,legendH=135;
  const label=rank?'LIANA magnitude rank':(metric==='IN'?'IN':'CA1')+' RNA log₂FC';
  const labelLines=figureLines(label,right-20,fs),legendY=top+labelLines.length*fs*1.25+16;parts.push(...labelLines.map((s,i)=>exampleText(legendX,top+i*fs*1.25,s)));
  for(let k=0;k<64;k++){
    const n=rank?k/63:limit*(1-2*k/63),color=rank?blend(value('rankColor')||'#b32243',1-n):exampleRnaColor(n,limit);
    parts.push('<rect x="'+legendX+'" y="'+(legendY+k*legendH/64)+'" width="13" height="'+(legendH/64+.1)+'" fill="'+color+'"/>');
  }
  const scale=rank?[[0,'0'],[.5,'0.5'],[1,'1']]:[[0,'+'+fmt(limit)],[.5,'0'],[1,'−'+fmt(limit)]];
  scale.forEach(([a,s])=>parts.push(exampleText(legendX+20,legendY+a*legendH+4,s)));
  if(rank)parts.push(exampleText(legendX,legendY+legendH+22,'Lower = stronger','font-size="12"'));
  const targetReserve=Math.max(...examplePopulations.map(p=>exampleTextWidth(p.short,fs)))+fs*1.2+26;
  let y=bottom+targetReserve;parts.push(exampleText(left+(width-left-right)/2,y,'Target / second binding partner','text-anchor="middle" font-weight="600"'));y+=fs*1.6+10;
  if(!rows.length){parts.push(exampleText(margin,y,'No candidates match the current filters.'));y+=25;}
  y=exampleBlock(parts,margin,y,cells.length+' occupied cells · '+rows.length+' all-source archived records. Gray: no retained/verified candidate, not a negative binding test.',width-2*margin,fs);
  y=exampleBlock(parts,margin,y,'Colored wire: same candidate shared by targets; not target-to-target signaling. D direct · S screen · I indirect · U unverified.',width-2*margin,fs);
  if($('sourceDotFullCaption')?.checked===true){
    y=exampleBlock(parts,margin,y,'↔ is adhesion. U/I placements follow archived expression roles; direct direction is unresolved. Molecular roles are not synaptic flow.',width-2*margin,fs);
    y=exampleBlock(parts,margin,y,'S superficial C2+C3 · D deep C1+C5 · C6 is the SST parent cluster. Colors show '+(rank?'saved native rank, not binding confidence.':'cKO/WT RNA effects, not factor loadings or interaction activity. ↑/↓ beside an occupied row gives the selected RNA effect direction.'),width-2*margin,fs);
  }
  return exampleSvg(width,y+12,fs,'Single-source CA1–interneuron interaction dotplot',parts,{metric:rank?'native pooled LIANA magnitude rank':(metric==='IN'?'IN':'CA1')+' RNA log2(cKO/WT)',selected_source:sources[0].id,source_records:rows.length,occupied_cells:cells.length,duplicate_rule:'Only identical corrected partners, endpoints, effects, rank and binding tier share a glyph. Full archived rows retained in downloads.',placeholder:'No entry in this selected candidate set; not a measured zero',colored_wires:'Shared target coverage for the same source and molecular candidate; not target-to-target binding',directions:'Molecular roles only; adhesion nondirectional and U/I direct direction unresolved'});
}
function bipartitePairFigure(rows){
  const fs=figureNumber('fontsize',13,12,24),margin=16,parts=[];
  const width=Math.ceil(Math.max(figureNumber('networkWidth',760,540,1800),fs*43));
  const leftX=Math.max(174,fs*13.4),rightX=width-leftX;
  const limit=exampleLimit(rows),nodes=new Map(),edges=exampleCanonicalCells(rows);
  for(const p of rows)for(const [population,gene,n] of [[p.CA1_sublayer,p.CA1_gene,p.CA1_log2FC],[p.IN_cluster,p.IN_gene,p.IN_log2FC]]){
    const id=population+'|'+gene;
    if(nodes.has(id)&&Math.abs(nodes.get(id).n-n)>1e-8)throw Error('Conflicting saved RNA effect for '+id);
    if(!nodes.has(id))nodes.set(id,{id,population,gene,n});
  }
  const step=Math.max(figureNumber('networkRowHeight',27,22,70),fs*1.5+5),groupHeader=fs*1.8,gap=18;
  const sides=[examplePopulations.slice(0,2),examplePopulations.slice(2)],counts=sides.map(groups=>[...nodes.values()].filter(n=>groups.some(g=>g.id===n.population)).length);
  const bodyHeight=Math.max(3,...counts)*step+2*groupHeader+gap,top=82,positions=new Map();
  parts.push(exampleText(margin,25,'CA1–interneuron molecular connections','font-size="'+(fs+4)+'" font-weight="700"'),exampleText(margin,49,'CA1 genes','font-weight="600"'),exampleText(width-margin,49,'Interneuron genes','text-anchor="end" font-weight="600"'));
  const defs=['<defs>'];
  for(const [id,color] of [['direct',value('networkLinkColor')||'#55636a'],['screen',value('screenColor')||'#9b742c'],['uncertain',value('uncertainColor')||'#7f8b90']])defs.push('<marker id="network-head-'+id+'" markerUnits="userSpaceOnUse" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto-start-reverse"><path d="M0 0L8 4L0 8Z" fill="'+color+'"/></marker>');
  defs.push('</defs>');parts.push(defs.join(''));
  const nodeParts=[];
  sides.forEach((groups,side)=>{
    const count=counts[side],unit=(bodyHeight-2*groupHeader-gap)/Math.max(1,count),x=side?rightX:leftX;
    let y=top;
    for(const group of groups){
      const members=[...nodes.values()].filter(n=>n.population===group.id).sort((a,b)=>a.gene.localeCompare(b.gene));
      if(!members.length)continue;
      const groupColor=value(group.color)||group.fallback;
      nodeParts.push(exampleText(side?x+29:x-29,y+fs,group.name,'text-anchor="'+(side?'start':'end')+'" font-weight="700" fill="'+groupColor+'"'));
      y+=groupHeader;
      nodeParts.push('<rect class="network-group-bar" data-population="'+group.id+'" x="'+(side?x+1:x-7)+'" y="'+y+'" width="6" height="'+members.length*unit+'" fill="'+groupColor+'"/>');
      members.forEach((n,j)=>{
        const cy=y+(j+.5)*unit,nh=Math.min(unit*.72,fs+6);positions.set(n.id,{x,y:cy});
        nodeParts.push('<g class="network-node" data-population="'+n.population+'" data-gene="'+n.gene+'" data-log2fc="'+n.n+'"><title>'+esc(pop(n.population)+' | '+n.gene+' '+plus(n.n)+' RNA log2(cKO/WT)')+'</title><rect x="'+(side?x+12:x-23)+'" y="'+(cy-nh/2)+'" width="11" height="'+nh+'" fill="'+exampleRnaColor(n.n,limit)+'"/>');
        nodeParts.push(exampleText(side?x+29:x-29,cy+fs*.35,n.gene+(n.n>0?' ↑':' ↓'),'text-anchor="'+(side?'start':'end')+'" font-weight="600"'),'<circle cx="'+x+'" cy="'+cy+'" r="2.5" fill="'+groupColor+'"/></g>');
      });
      y+=members.length*unit+gap;
    }
  });
  for(const cell of edges){
    const p=cell.rows[0],a=positions.get(p.CA1_sublayer+'|'+p.CA1_gene),b=positions.get(p.IN_cluster+'|'+p.IN_gene);
    const direction=heatmapMolecularDirection(p),uncertain=['unverified','indirect'].includes(p.binding_status),type=uncertain?'uncertain':p.binding_status==='screen'?'screen':'direct';
    const color=type==='direct'?(value('networkLinkColor')||'#55636a'):type==='screen'?(value('screenColor')||'#9b742c'):(value('uncertainColor')||'#7f8b90');
    const bend=(b.x-a.x)*.42,alpha=figureNumber('networkOpacity',65,15,100)/100;
    const marker=type==='screen'?'screen':'direct';
    parts.push('<g class="lr-ribbon reviewed-network-link" tabindex="0" data-key="'+esc(ribbonKey(p))+'" data-binding="'+p.binding_status+'" data-direction="'+direction+'" data-records="'+cell.rows.length+'"><title>'+esc(p.corrected_pair+' | '+pop(p.CA1_sublayer)+' / '+pop(p.IN_cluster)+' | '+p.binding_verdict+' | '+p.molecular_form+' | '+cell.rows.length+' archived record(s); local P60 contact predicted.')+'</title>');
    parts.push('<path d="M'+a.x+' '+a.y+'C'+(a.x+bend)+' '+a.y+' '+(b.x-bend)+' '+b.y+' '+b.x+' '+b.y+'" fill="none" stroke="'+color+'" stroke-width="'+figureNumber('networkLineWidth',1.25,.4,8)+'" opacity="'+alpha+'"'+(p.binding_status!=='direct'?' stroke-dasharray="4 3"':'')+(direction==='both'||direction==='left'?' marker-start="url(#network-head-'+marker+')"':'')+(direction==='both'||direction==='right'?' marker-end="url(#network-head-'+marker+')"':'')+'/></g>');
  }
  parts.push(...nodeParts);
  let y=top+bodyHeight+24;
  if(!rows.length){parts.push(exampleText(margin,y,'No candidates match the current filters.'));y+=25;}
  const legendX=margin,legendW=100;
  for(let k=0;k<32;k++){const n=limit*(k/31*2-1);parts.push('<rect x="'+(legendX+k*legendW/32)+'" y="'+y+'" width="'+(legendW/32+.1)+'" height="12" fill="'+exampleRnaColor(n,limit)+'"/>');}
  parts.push(exampleText(legendX,y+fs+16,'−'+fmt(limit)),exampleText(legendX+legendW,y+fs+16,'+'+fmt(limit),'text-anchor="end"'),exampleText(legendX+legendW+20,y+11,'Node color: RNA log₂(cKO/WT)'));
  y+=fs+38;
  y=exampleBlock(parts,margin,y,rows.length+' archived records · '+edges.length+' connections · '+nodes.size+' population–gene nodes. Identical reciprocal NRXN1–NLGN1 entries share one connection.',width-2*margin,fs);
  y=exampleBlock(parts,margin,y,'Single head: ligand to receptor/target; double heads: adhesion. Dashed: screen, indirect or unverified. U/I links have no directional tips. Molecular arrows are not synaptic flow.',width-2*margin,fs);
  y=exampleBlock(parts,margin,y,'Superficial C2+C3 · deep C1+C5 · C6 is the SST parent. All local P60 contacts remain predictions. Link width is a display setting, not interaction strength.',width-2*margin,fs);
  return exampleSvg(width,y+12,fs,'Two-sided CA1–interneuron molecular connection diagram',parts,{metric:'Node RNA log2(cKO/WT)',source_records:rows.length,connections:edges.length,nodes:nodes.size,arrows:'Reviewed molecular direction; not synaptic transmission',link_width:'Constant display setting; no strength inferred',contact_validation:'All local P60 contacts predicted'});
}
