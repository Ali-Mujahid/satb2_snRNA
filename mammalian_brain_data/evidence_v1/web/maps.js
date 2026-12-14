async function maps(current){
 html('evbody',card(head('Published coordinates','Inspect non-pyramidal populations')+controls(label('Cohort','ecohort'),label('Source group','egroup'),label('Colour by','egene'),label('Highlight','ethr'),label('Palette','epal'))+
 '<p class="note" id="emapstate" role="status">Decoding map…</p><div class="evcanvas"><canvas width="1500" height="880" id="emap" aria-label="Focused RNA embedding"></canvas></div><div class="row"><span id="emaptip">Drag to pan. Hover to inspect a point.</span>'+controls('<button id="ezoom">+</button><button id="eminus">−</button><button class="quiet" id="efit">Fit</button><button class="quiet" id="epng">↓ PNG</button><button id="ecsv">↓ Highlighted CSV</button><button class="quiet" id="eallcsv">↓ Group CSV</button>')+'</div><div id="emapdesc"></div>')+
 card(head('Interpretation','What is highlighted?')+'<p>Colour shows the selected measurement within a group. Gray shows the rest of the released embedding, including profiles below the selected threshold. “Other profiles” in the human PFC map have no assigned astrocyte measurement. The coordinates retain the source geometry within each view.</p><p>In mouse controls, inspect 23-2 (Slc17a6, Fam237a) or 59 (Slc32a1, Grp). In human pons, inspect clusters 374 and 381 with the two-UMI filter. In the PFC, switch between the promoter and repeat-overlapping peaks. The ≥50% threshold refers to the fraction of a peak that overlaps repeats.</p>'+controls(dl('target_markers','astro_map_values','pons_sources'),'<a href="#boxplots">Compare donors ↗</a><a href="#umap">Original UMAPs ↗</a>')));
 const el=$('emap'),ctx=el.getContext('2d'),w=el.width,h=el.height;
 options('ecohort',Object.entries(cat.maps).map(([k,v])=>[k,v.title]));
 const scales={Ocean:['#9ccfc5','#008f99','#10285a'],Ember:['#ffbd67','#d33d38','#5b1263'],Violet:['#e8a7db','#944eb4','#331466']};
 options('epal',Object.keys(scales));let seq=0,m,xy,labels,v,idx,loc,gene,zoom=1,dx=0,dy=0,last,drag,frame;
 const point=i=>[m.limits[0]+xy[i*2]/65535*(m.limits[1]-m.limits[0]),m.limits[2]+xy[i*2+1]/65535*(m.limits[3]-m.limits[2])];
 function draw(){
  if(!current()||!idx)return;
  const [a,b,c,d]=m.limits,scale=zoom*Math.min((w-52)/(b-a),(h-98)/(d-c)),sx=(b-a)*scale/65535,sy=(d-c)*scale/65535,ox=w/2+dx-32767.5*sx,oy=h/2+dy+32767.5*sy;
  const colors=scales[val('epal')],lut=Array.from({length:128},(_,i)=>color(colors,i/127)),top=m.high[gene];
  ctx.fillStyle='white';ctx.fillRect(0,0,w,h);ctx.save();ctx.beginPath();ctx.rect(0,44,w,h-91);ctx.clip();
  const im=ctx.getImageData(0,0,w,h),buf=new Uint32Array(im.data.buffer);
  for(let i=0;i<m.ncells;i++){
   let x=Math.round(ox+sx*xy[i*2]),y=Math.round(oy-sy*xy[i*2+1]);loc[i*2]=x;loc[2*i+1]=y;
   if(x<0||x>w-2||y<44||y>=h-49)continue;let j=x+y*w;buf[j]=buf[j+1]=buf[j+w]=buf[j+w+1]=0xffdfd6cd
  }
  ctx.putImageData(im,0,0);
  const rad=idx.length<3000?4:idx.length<50000?3:2;
  for(let i of idx){let x=loc[2*i],y=loc[2*i+1];if(x<0||x>=w||y<44||y>=h-48)continue;
   ctx.fillStyle=lut[clip(Math.round(127*v[i]/top),0,127)];ctx.fillRect(x-rad,y-rad,rad*2,rad*2)}
  ctx.restore();ctx.font='bold 24px Arial';ctx.fillStyle='#153547';ctx.fillText(m.title+'   /   '+(val('egroup')||'All groups')+'   /   '+m.genes[gene],18,32,w-36);
  ctx.font='21px Arial';ctx.fillText(count(idx.length)+' highlighted  ·  '+$('ethr').selectedOptions[0].text+'  ·  '+m.units,18,h-14,w-465);
  if(!m.binary){for(let i=0;i<128;i++){ctx.fillStyle=lut[i];ctx.fillRect(w-330+1.6*i,h-32,2,18)}ctx.fillText('0',w-356,h-14);ctx.fillText('≥ '+fmt(top),w-112,h-14,110)}
 }
 function refresh(){
  if(!m)return;
  const n=m.ncells;gene=+val('egene');const target=m.groups.indexOf(val('egroup')),min=+val('ethr');
  v=new (m.binary?Uint8Array:Float32Array)(last,4*n+n+(4-n%4)%4+gene*n*(m.binary?1:4),n);
  idx=[];let denom=0;
  for(let i=0;i<n;i++)if(target<0||labels[i]===target){denom++;if(min===0?v[i]>0:v[i]>=min)idx.push(i)}
  idx.sort((i,j)=>v[i]-v[j]);html('emapstate',`<b>${count(idx.length)} of ${count(denom)} (${pct(100*idx.length/denom)})</b> · ${count(n)} profiles in view · ${m.units}`);
  html('emapdesc',note(m.binary?'Binary co-detection within the marker gate. Profiles outside the gate supply spatial context only.':'Above zero indicates detection. Colour saturates at the 98th percentile of positive values across this view. Highlighted CSV includes all matches at every zoom. Group CSV includes zero measurements.'));
  draw()
 }
 function fit(){zoom=1;dx=dy=0;draw()}
 async function loadMap(){
  const key=val('ecohort'),n=++seq,p=cat.maps[key];m=idx=null;ctx.clearRect(0,0,w,h);html('emapstate','Loading '+esc(p.title)+'…');
  for(let id of ['egroup','egene','ethr','epng','ecsv','eallcsv'])$(id).disabled=true;
  const buff=await unzip([await group(p)]).arrayBuffer();if(n!==seq||!current())return;
  last=buff;m=p;xy=new Uint16Array(buff,0,2*m.ncells);labels=new Uint8Array(buff,4*m.ncells,m.ncells);loc=new Int32Array(2*m.ncells);
  options('egroup',m.binary?[m.target]:[['','All groups'],...m.groups],m.target);
  options('egene',m.genes.map((k,i)=>[i,k]));options('ethr',key==='pons'?[['2','≥2 UMIs'],['0','Detected']]:[['0','Detected']]);
  for(let id of ['egroup','egene','ethr','epng','ecsv','eallcsv'])$(id).disabled=false;
  fit();refresh()
 }
 $('ecohort').onchange=()=>loadMap().catch(fail);for(const id of ['egroup','egene','ethr','epal'])$(id).onchange=refresh;
 $('ezoom').onclick=()=>{if(zoom<16){zoom*=2;dx*=2;dy*=2;draw()}};$('eminus').onclick=()=>{if(zoom>1){zoom/=2;dx/=2;dy/=2;draw()}};$('efit').onclick=fit;
 $('epng').onclick=()=>el.toBlob(b=>save(b,'SATB2_'+val('ecohort')+'_'+gene+'.png'));
 $('eallcsv').onclick=()=>{
  if(!m)return;
  const target=m.groups.indexOf(val('egroup')),key=val('ecohort'),parts=['cohort,group,UMAP1,UMAP2,measurement,value\n'];
  for(let j=0;j<m.ncells;j+=10000){
   const lines=[];
   for(let i=j;i<Math.min(m.ncells,j+10000);i++)if(target<0||labels[i]===target)lines.push([key,'"'+m.groups[labels[i]]+'"',...point(i),m.genes[gene],v[i]].join(','));
   if(lines.length)parts.push(lines.join('\n')+'\n')
  }
  save(new Blob(parts,{type:'text/csv'}),'SATB2_'+key+'_group.csv')
 };
 $('ecsv').onclick=()=>{let parts=['cohort,group,UMAP1,UMAP2,measurement,value\n'];for(let j=0;j<idx.length;j+=10000)parts.push(idx.slice(j,j+10000).map(i=>[val('ecohort'),'"'+m.groups[labels[i]]+'"',...point(i),m.genes[gene],v[i]].join(',')+'\n').join(''));save(new Blob(parts,{type:'text/csv'}),'SATB2_'+val('ecohort')+'_highlighted.csv')};
 el.onpointerdown=e=>{drag=[e.clientX,e.clientY,dx,dy];el.setPointerCapture(e.pointerId)};el.onpointerup=el.onpointercancel=()=>drag=null;
 el.onpointermove=e=>{if(!idx)return;let s=w/el.clientWidth;
 if(drag){dx=drag[2]+(e.clientX-drag[0])*s;dy=drag[3]+(e.clientY-drag[1])*s;cancelAnimationFrame(frame);frame=requestAnimationFrame(draw);return}
 let hit=-1,dist=300;for(let i of idx){let a=(e.offsetX*s-loc[2*i])**2+(e.offsetY*s-loc[2*i+1])**2;if(a<=dist){dist=a;hit=i}}
 $('emaptip').textContent=hit<0?'Hover on a highlighted profile. Drag to pan.':m.groups[labels[hit]]+' · '+m.genes[gene]+' '+fmt(v[hit])+' · UMAP '+point(hit).map(fmt).join(', ')};
 await loadMap()
}
