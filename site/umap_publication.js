/* Publication UMAP composition. Each selected nucleus stays a vector mark;
 * export dimensions never depend on the screen canvas or its pixel density. */
(function (global) {
  'use strict';
  const PX_PER_MM=96/25.4, PT_TO_PX=96/72;
  const finite=x=>typeof x==='number'&&Number.isFinite(x);
  const clamp=(v,lo,hi,d)=>finite(+v)?Math.max(lo,Math.min(hi,+v)):d;
  const escape=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'}[c]));
  const idSort=(a,b)=>String(a).localeCompare(String(b),'en',{numeric:true});
  const defaults=()=>({widthMM:178,heightMM:120,dpi:600,fontPt:8.5,legend:'bottom',legendColumns:2,legendFontPt:8,title:true,titleText:'',transparent:false,boundary:false,axes:false,view:'full',halo:true,labelColor:'#253e50',labelMatch:false,avoidOverlap:true,shape:'circle'});
  function settings(value={}) {
    if(!value||typeof value!=='object'||Array.isArray(value))value={};const d=defaults();return {...d,...value,titleText:typeof value.titleText==='string'?value.titleText:'',widthMM:clamp(value.widthMM,40,400,d.widthMM),heightMM:clamp(value.heightMM,35,400,d.heightMM),dpi:[300,600,1200].includes(+value.dpi)?+value.dpi:d.dpi,fontPt:clamp(value.fontPt,6,24,d.fontPt),legendFontPt:clamp(value.legendFontPt,6,20,d.legendFontPt),legendColumns:Math.round(clamp(value.legendColumns,1,4,2)),legend:['bottom','right','none'].includes(value.legend)?value.legend:d.legend,view:value.view==='viewport'?'viewport':'full',shape:value.shape==='square'?'square':'circle',labelColor:/^#[0-9a-f]{6}$/i.test(value.labelColor)?value.labelColor:d.labelColor};
  }
  function wrap(text,maxWidth,font,measure) {
    const tokens=String(text).split(/\s+/),lines=[];let current='';
    for(let word of tokens){
      while(measure(word,font)>maxWidth&&word.length>1){let cut=Math.max(1,Math.floor(word.length*maxWidth/measure(word,font)));while(cut>1&&measure(word.slice(0,cut),font)>maxWidth)cut--;if(current){lines.push(current);current='';}lines.push(word.slice(0,cut));word=word.slice(cut);}
      const next=current?current+' '+word:word;if(current&&measure(next,font)>maxWidth){lines.push(current);current=word;}else current=next;
    }
    if(current)lines.push(current);return lines.length?lines:[''];
  }
  function labelLayout(clusters,plot,font,opts,measure) {
    const labels=[],boxes=[],maxWidth=Math.min(180,plot.w*.37),line=font*1.16;
    for(const c of clusters.slice().sort((a,b)=>b.n-a.n||idSort(a.id,b.id))){
      const lines=wrap(c.text,maxWidth,font,measure),w=Math.max(...lines.map(s=>measure(s,font)))+6,h=lines.length*line+4;
      const offsets=opts.avoidOverlap?[[0,0],[0,-h],[0,h],[w*.55,-h*.6],[-w*.55,-h*.6],[w*.6,h*.6],[-w*.6,h*.6],[0,-2*h],[0,2*h],[w,0],[-w,0]]:[[0,0]];
      let chosen=null,best=Infinity;
      for(const [dx,dy]of offsets){
        const x=Math.max(plot.x+w/2+2,Math.min(plot.x+plot.w-w/2-2,c.x+(c.dx||0)+dx));
        const y=Math.max(plot.y+h/2+2,Math.min(plot.y+plot.h-h/2-2,c.y+(c.dy||0)+dy));
        const box={x:x-w/2,y:y-h/2,w,h};let overlap=0;
        for(const b of boxes)overlap+=Math.max(0,Math.min(box.x+w,b.x+b.w)-Math.max(box.x,b.x))*Math.max(0,Math.min(box.y+h,b.y+b.h)-Math.max(box.y,b.y));
        const score=overlap*100+Math.hypot(x-c.x,y-c.y);if(score<best){best=score;chosen={...c,x,y,lines,box,leader:Math.hypot(x-c.x,y-c.y)>font*1.5,anchorX:c.x,anchorY:c.y};}if(overlap===0)break;
      }
      labels.push(chosen);boxes.push(chosen.box);
    }
    return labels;
  }
  function compose(scene,options={},measure=(s,f)=>String(s).length*f*.54) {
    if(!scene?.points?.length)throw Error('Choose nuclei to export first.');
    const o=settings(options),w=o.widthMM*PX_PER_MM,h=o.heightMM*PX_PER_MM,font=o.fontPt*PT_TO_PX,legendFont=o.legendFontPt*PT_TO_PX;
    const title=o.titleText.trim()||scene.title,titleLines=wrap(title,w-24,14,measure),subtitleLines=wrap(scene.subtitle,w-24,10,measure);
    const margin=12,header=o.title?12+titleLines.length*17+subtitleLines.length*12+5:margin,warning=scene.displayOnly?21:0;
    const plot={x:margin,y:header+warning,w:w-2*margin,h:h-2*margin};
    const b=scene.frame;if(!b||![b.xmin,b.xmax,b.ymin,b.ymax].every(finite))throw Error('The saved UMAP has no finite coordinate frame.');
    const zoom=o.view==='viewport'?(scene.view?.zoom||1):1;
    const unit=Math.min((plot.w-28)/Math.max(1e-9,b.xmax-b.xmin),(plot.h-28)/Math.max(1e-9,b.ymax-b.ymin))*zoom;
    const panX=o.view==='viewport'?(scene.view?.panX||0)*plot.w/(scene.previewWidth||plot.w):0;
    const panY=o.view==='viewport'?(scene.view?.panY||0)*plot.h/(scene.previewHeight||plot.h):0;
    const project=p=>({x:plot.x+plot.w/2+(p.x-(b.xmin+b.xmax)/2)*unit+panX,y:plot.y+plot.h/2-(p.y-(b.ymin+b.ymax)/2)*unit+panY});
    const groups=new Map(),points=scene.points.map(p=>{const q=project(p),c=groups.get(p.clusterId)||{id:p.clusterId,text:p.clusterText,color:p.color,x:0,y:0,n:0,dx:p.labelDx||0,dy:p.labelDy||0};c.x+=q.x;c.y+=q.y;c.n++;groups.set(p.clusterId,c);return {...q,color:p.color,nucleusId:p.nucleusId,clusterId:p.clusterId};});
    const centers=[...groups.values()].map(c=>({...c,x:c.x/c.n,y:c.y/c.n})).filter(c=>c.x>=plot.x&&c.x<=plot.x+plot.w&&c.y>=plot.y&&c.y<=plot.y+plot.h);
    const labels=scene.showLabels?labelLayout(centers,plot,font,o,measure):[];
    let width=w,height=plot.y+plot.h+margin;const legend=[];
    const entries=o.legend==='none'?[]:scene.legend||[];
    if(entries.length){
      const right=o.legend==='right',cols=right?1:o.legendColumns,legendWidth=right?Math.max(210,w*.46):plot.w,colWidth=legendWidth/cols;
      const x0=right?w+10:plot.x,y0=right?plot.y:height+10;let y=y0;
      for(let i=0;i<entries.length;i+=cols){let rowHeight=0;for(let j=0;j<cols&&i+j<entries.length;j++){
        const e=entries[i+j],lines=wrap(e.label,colWidth-25,legendFont,measure);legend.push({...e,x:x0+j*colWidth,y,lines});rowHeight=Math.max(rowHeight,lines.length*legendFont*1.2+8);
      }y+=rowHeight;}
      width=right?w+legendWidth+22:w;height=Math.max(height,y+margin);
    }
    return {options:o,width,height,widthMM:width/PX_PER_MM,heightMM:height/PX_PER_MM,plot,font,legendFont,points,labels,legend,guide:(scene.guide||[]).map(project),title,titleLines,subtitleLines,subtitle:scene.subtitle,warning:scene.displayOnly?(scene.schematic?'SCHEMATIC · not original UMAP or measured anatomy':'DISPLAY LAYOUT · intercluster distances / placement altered'):null,metadata:{...scene.metadata,figure_settings:o,selected_nuclei:scene.points.length,vector_nucleus_marks:points.length,visible_in_plot:points.filter(p=>p.x>=plot.x&&p.x<=plot.x+plot.w&&p.y>=plot.y&&p.y<=plot.y+plot.h).length,source_coordinates_modified:false,display_only:scene.displayOnly,display_notice:scene.notice,full_category_legend:scene.legend}};
  }
  function svg(plan,scene) {
    const p=plan,plot=p.plot,o=p.options,parts=[`<svg xmlns="http://www.w3.org/2000/svg" width="${p.widthMM.toFixed(3)}mm" height="${p.heightMM.toFixed(3)}mm" viewBox="0 0 ${p.width.toFixed(3)} ${p.height.toFixed(3)}" font-family="Arial, Helvetica, sans-serif" role="img" aria-labelledby="title desc">`, `<title id="title">${escape(p.title)}</title><desc id="desc">${escape(scene.notice)} Every selected nucleus is a vector mark; labels are editable text.</desc>`, `<metadata>${escape(JSON.stringify(p.metadata))}</metadata>`,`<defs><clipPath id="plot-clip"><rect x="${plot.x}" y="${plot.y}" width="${plot.w}" height="${plot.h}"/></clipPath></defs>`];
    if(!o.transparent)parts.push(`<rect width="100%" height="100%" fill="#ffffff"/>`);
    function text(t,x,y,size,color='#253e50',attrs=''){parts.push(`<text x="${x.toFixed(3)}" y="${y.toFixed(3)}" font-size="${size}" fill="${escape(color)}" ${attrs}>${escape(t)}</text>`);}
    if(o.title){p.titleLines.forEach((s,i)=>text(s,12,20+i*17,14,'#203b4c','font-weight="600"'));p.subtitleLines.forEach((s,i)=>text(s,12,20+p.titleLines.length*17+i*12,10));}
    if(p.warning)text(p.warning,12,plot.y-7,10,'#945920','font-weight="600"');
    parts.push('<g id="nuclei" clip-path="url(#plot-clip)">');
    if(p.guide.length)parts.push(`<polyline points="${p.guide.map(q=>q.x.toFixed(3)+','+q.y.toFixed(3)).join(' ')}" fill="none" stroke="#e4edf1" stroke-width="18"/>`);
    parts.push(`<g fill-opacity="${scene.opacity}">`);
    for(const q of p.points){const a=`fill="${escape(q.color)}" data-nucleus-id="${escape(q.nucleusId)}" data-cluster="${escape(q.clusterId)}"`;
      parts.push(o.shape==='square'?`<rect x="${(q.x-scene.size/2).toFixed(3)}" y="${(q.y-scene.size/2).toFixed(3)}" width="${scene.size}" height="${scene.size}" ${a}/>`:`<circle cx="${q.x.toFixed(3)}" cy="${q.y.toFixed(3)}" r="${scene.size/2}" ${a}/>`);
    }
    parts.push('</g></g><g id="editable-cluster-labels">');
    for(const l of p.labels){if(l.leader)parts.push(`<path d="M${l.anchorX.toFixed(3)} ${l.anchorY.toFixed(3)} L${l.x.toFixed(3)} ${l.y.toFixed(3)}" fill="none" stroke="#667987" stroke-width="0.6"/>`);l.lines.forEach((s,i)=>text(s,l.x,l.y+(i-(l.lines.length-1)/2)*p.font*1.16+p.font*.32,p.font,o.labelMatch?l.color:o.labelColor,`text-anchor="middle" font-weight="600"${o.halo?' stroke="#ffffff" stroke-opacity="0.92" stroke-width="2.5" stroke-linejoin="round" paint-order="stroke"':''}`));}
    parts.push('</g><g id="editable-legend">');
    for(const e of p.legend){parts.push(`<circle cx="${e.x+5}" cy="${e.y+5}" r="4" fill="${escape(e.color)}"/>`);e.lines.forEach((s,i)=>text(s,e.x+17,e.y+9+i*p.legendFont*1.2,p.legendFont));}
    parts.push('</g>');
    if(o.boundary)parts.push(`<rect x="${plot.x}" y="${plot.y}" width="${plot.w}" height="${plot.h}" fill="none" stroke="#253e50" stroke-width="0.8"/>`);
    if(o.axes){const x=plot.x+17,y=plot.y+plot.h-17;parts.push(`<path d="M${x} ${y-30} L${x} ${y} L${x+30} ${y}" fill="none" stroke="#253e50" stroke-width="0.8"/>`);text('UMAP 1',x+34,y+3,9);text('UMAP 2',x-4,y-35,9);}
    parts.push('</svg>');return parts.join('\n');
  }
  function paint(ctx,plan,scene,scale=1) {
    const p=plan,o=p.options;ctx.scale(scale,scale);ctx.clearRect(0,0,p.width,p.height);if(!o.transparent){ctx.fillStyle='#ffffff';ctx.fillRect(0,0,p.width,p.height);}
    function text(s,x,y,size,color='#253e50',weight='400',align='left'){ctx.font=weight+' '+size+'px Arial, Helvetica, sans-serif';ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(s,x,y);}
    if(o.title){p.titleLines.forEach((s,i)=>text(s,12,20+i*17,14,'#203b4c','600'));p.subtitleLines.forEach((s,i)=>text(s,12,20+p.titleLines.length*17+i*12,10));}if(p.warning)text(p.warning,12,p.plot.y-7,10,'#945920','600');
    ctx.save();ctx.beginPath();ctx.rect(p.plot.x,p.plot.y,p.plot.w,p.plot.h);ctx.clip();
    if(p.guide.length){ctx.beginPath();ctx.strokeStyle='#e4edf1';ctx.lineWidth=18;p.guide.forEach((q,i)=>i?ctx.lineTo(q.x,q.y):ctx.moveTo(q.x,q.y));ctx.stroke();}
    ctx.globalAlpha=scene.opacity;for(const q of p.points){ctx.fillStyle=q.color;if(o.shape==='square')ctx.fillRect(q.x-scene.size/2,q.y-scene.size/2,scene.size,scene.size);else{ctx.beginPath();ctx.arc(q.x,q.y,scene.size/2,0,Math.PI*2);ctx.fill();}}ctx.restore();
    for(const l of p.labels){if(l.leader){ctx.beginPath();ctx.moveTo(l.anchorX,l.anchorY);ctx.lineTo(l.x,l.y);ctx.lineWidth=.6;ctx.strokeStyle='#667987';ctx.stroke();}l.lines.forEach((s,i)=>{const y=l.y+(i-(l.lines.length-1)/2)*p.font*1.16+p.font*.32;ctx.font='600 '+p.font+'px Arial, Helvetica, sans-serif';ctx.textAlign='center';if(o.halo){ctx.strokeStyle='rgba(255,255,255,.92)';ctx.lineWidth=2.5;ctx.lineJoin='round';ctx.strokeText(s,l.x,y);}text(s,l.x,y,p.font,o.labelMatch?l.color:o.labelColor,'600','center');});}
    for(const e of p.legend){ctx.beginPath();ctx.arc(e.x+5,e.y+5,4,0,Math.PI*2);ctx.fillStyle=e.color;ctx.fill();e.lines.forEach((s,i)=>text(s,e.x+17,e.y+9+i*p.legendFont*1.2,p.legendFont));}
    if(o.boundary){ctx.strokeStyle='#253e50';ctx.lineWidth=.8;ctx.strokeRect(p.plot.x,p.plot.y,p.plot.w,p.plot.h);}
    if(o.axes){const x=p.plot.x+17,y=p.plot.y+p.plot.h-17;ctx.beginPath();ctx.moveTo(x,y-30);ctx.lineTo(x,y);ctx.lineTo(x+30,y);ctx.strokeStyle='#253e50';ctx.lineWidth=.8;ctx.stroke();text('UMAP 1',x+34,y+3,9);text('UMAP 2',x-4,y-35,9);}
  }
  function pngDimensions(plan) {
    const scale=plan.options.dpi/96,width=Math.round(plan.width*scale),height=Math.round(plan.height*scale);
    if(width>16000||height>16000||width*height>100000000)throw Error('This PNG would exceed 100 megapixels or 16,000 pixels per edge. Use SVG for unlimited scaling, or choose 600 dpi / smaller dimensions.');
    return {width,height,scale};
  }
  function crc32(bytes){let crc=-1;for(const byte of bytes){crc^=byte;for(let k=0;k<8;k++)crc=(crc>>>1)^((crc&1)?0xedb88320:0);}return (crc^-1)>>>0;}
  // Browsers write 96-dpi PNG metadata. Replace pHYs with the actual chosen dpi.
  async function pngResolution(blob,dpi){
    const bytes=new Uint8Array(await blob.arrayBuffer()),chunks=[];let pos=8;
    const view=new DataView(bytes.buffer);while(pos<bytes.length){const n=view.getUint32(pos),type=String.fromCharCode(...bytes.slice(pos+4,pos+8));if(type!=='pHYs')chunks.push(bytes.slice(pos,pos+n+12));pos+=n+12;}
    const chunk=new Uint8Array(21),v=new DataView(chunk.buffer),ppm=Math.round(dpi/.0254);v.setUint32(0,9);chunk.set([112,72,89,115],4);v.setUint32(8,ppm);v.setUint32(12,ppm);chunk[16]=1;v.setUint32(17,crc32(chunk.slice(4,17)));chunks.splice(1,0,chunk);return new Blob([bytes.slice(0,8),...chunks],{type:'image/png'});
  }
  async function save(scene,options,format,download) {
    const p=compose(scene,options),stem=['SATB2',scene.tool,scene.population,scene.basis,scene.layout,scene.condition].join('_').replace(/[^a-zA-Z0-9_.-]/g,'_');
    if(format==='svg'){const source=svg(p,scene);download(stem+'.svg',source,'image/svg+xml;charset=utf-8');return {plan:p,bytes:source.length};}
    if(format!=='png')throw Error('Choose SVG or PNG.');
    const dims=pngDimensions(p),canvas=document.createElement('canvas');canvas.width=dims.width;canvas.height=dims.height;const ctx=canvas.getContext('2d');if(!ctx)throw Error('The image canvas could not be created.');
    try {paint(ctx,p,scene,dims.scale);const blob=await new Promise(resolve=>canvas.toBlob(resolve,'image/png'));if(!blob)throw Error('The browser could not allocate this PNG. Use SVG or a lower dpi.');const output=await pngResolution(blob,p.options.dpi);download(stem+'_'+p.options.dpi+'dpi.png',output,'image/png');return {plan:p,...dims};}finally{canvas.width=canvas.height=1;}
  }
  const api=Object.freeze({defaults,settings,compose,svg,paint,save,pngDimensions,pngResolution,wrap,labelLayout});global.SATB2_UMAP_PUBLICATION=api;if(typeof module!=='undefined'&&module.exports)module.exports=api;
})(typeof window==='undefined'?globalThis:window);
