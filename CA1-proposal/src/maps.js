 if(view==='map'||view==='umap'||view==='laminar'){
  const um=view==='umap',ref=view==='laminar',flat=!um&&!ref&&v('maptype')==='flat',stretch=!um&&!ref&&v('maptype')==='stretch',depth=!ref&&v('paint')==='depth',gs=['Lrmp','Ndst4','Trib2','Peg10'];
  const panes=ref?gs.map((k,i)=>({name:k,points:D.ref.map((r,j)=>[r[0],r[1],r[i+2],1,j]),has:true})):ids.flatMap(i=>{
   const counts=raw(i,g);
   if(!counts&&!depth)warn(D.donors[i]+' · '+g+' not assayed.');
   return (um?[null]:on('allsections')?sections[i]:[num('section'+i)]).map(s=>{
    const a=D.cells[i],pts=[];
    a.forEach((r,j)=>{if(!um&&r[0]!==s)return;const value=counts?norm(r,counts[j]):null;
     pts.push([r[um?6:1],um?-r[7]:flat?r[3]:r[2],value,band(r),j]);
    });
    const pos=avg(pts.map(p=>a[p[4]][i===2?9:8]));
    return {i,name:donor(i)+(um?'':'    /    §'+s+'    '+(i===2?'ML ':'AP ')+fixed(pos)+' mm'),points:pts,has:!!counts,counts};
   });
  });
  const n=panes.length,cols=n===1||W<860||(!um&&!ref&&on('wide'))?1:2,pw=(W-36)/cols,ph=Math.round(H/(n===1?1:2)*(flat||stretch?num('expand')/100:1)),left=flat?Math.max(92,Math.min(pw*.29,Math.max(B[0].length,B[2].length)*f*.54+20)):12;
  heading=ref?'Dorsal CA1 · laminar reference':(um?'WT MERFISH · UMAP':flat?'WT CA1 · expanded depth':stretch?'WT CA1 · stretched y axis':'WT CA1 · physical sections')+'  /  '+(depth?'Depth bands':g);
  sub=ref?'Pachicano et al. · supplementary figure 5':um?'Independent embeddings by experiment':flat?'Local radial rank · deep to superficial':stretch?'Expanded tissue view. Horizontal scale only.':'Measured coordinates · equal x and y scale';
  rows=[ref?['marker','x_um','y_um','log_signal']:['donor','section','index_in_donor','x_mm','y_mm','depth_rank','depth_um','band','panel_total','UMAP1','UMAP2','CCF_AP','CCF_ML','region',g+'_count',g+'_log']];
  if(legend){
   if(depth)B.forEach((k,i)=>{dot(34+i*W*.3,top,6,bc[i]);T(48+i*W*.3,top+5,k,f,c.ink,'start',true,0,W*.26)});
   else{T(26,top+4,ref?'Log signal':'Log expression',f*.91);scale(224,top+3,Math.min(W*.25,245),'0+', '≥'+cap);dot(W-147,top-2,5,c.zero);T(W-134,top+4,'Zero',f*.9)}
   top+=30;
  }
  let numCells=0;
  panes.forEach(({i,name,points,has,counts},k)=>{
   const x0=18+k%cols*pw,y0=top+Math.floor(k/cols)*ph,x=x0+left,y=y0+40,w=pw-left-18,h=ph-62;
   T(x0+8,y0+19,name,f*1.04,c.ink,'start',true,0,pw-95);T(x0+pw-16,y0+19,'n='+points.length,f*.83,c.wire,'end');
   const a=points.map(p=>p[0]),b=points.map(p=>p[1]),lo=Math.min(...a),hi=Math.max(...a),bot=flat?0:Math.min(...b),up=flat?1:Math.max(...b);
   const p=Math.min(w/(hi-lo),h/(up-bot)),X=u=>x+w/2+(u-(lo+hi)/2)*(flat||stretch?w/(hi-lo):p),Y=t=>y+h/2+(t-(bot+up)/2)*(flat||stretch?h/(up-bot):p);
   if(flat)B.forEach((nm,j)=>{
    if(grid){R(x,Y(j/3),w,h/3,mix(c.bg,bc[j],.055));if(j)L(x,Y(j/3),x+w,Y(j/3),c.wire,.9,'4 4',.65)}
    T(x-10,Y((j+.5)/3)+5,nm,f*.86,bc[j], 'end',true,0,left-16)
   });
   points.sort((a,b)=>a[2]-b[2]).forEach(([u,t,value,m,j])=>{
    const r=ref?null:D.cells[i][j],color=depth?bc[m]:!value?c.zero:mix(c.low,c.high,value/cap);
    dot(X(u),Y(t),rad,color,(ref?name:D.donors[i]+' · §'+r[0]+' · '+B[m]+' · '+g)+' · '+(has?fixed(value,3):'not assayed'),!has&&!depth?.26:alpha);
    rows.push(ref?[name,u,t,value]:[D.donors[i],r[0],j,...r.slice(1,5),B[m],...r.slice(5),has?counts[j]:null,value]);
   });
   if(!has&&!depth){R(x+w*.16,y+h/2-18,w*.68,35,c.bg,'none',.94);T(x+w/2,y+h/2+5,'Not assayed',f,c.ink,'middle',true)}
   if(!flat&&!um&&legend){
    let d=ref?200:.2,px=stretch?w/(hi-lo):p;while(d*px>w*.28)d/=2;
    L(x+6,y+h+9,x+6+d*px,y+h+9,c.ink,2.4);T(x+12+d*px,y+h+14,fixed(d*(ref?1:1000),0)+' µm',f*.72)
   }
   frame(x-5,y-5,w+10,h+10);numCells+=points.length;
  });
  bottom=top+Math.ceil(n/cols)*ph+8;
  metrics=ref?[[D.ref.length,'CA1d cells'],[4,'reference genes']]:[[numCells.toLocaleString('en-US'),'cells on screen'],[panes.length,um?'embeddings shown':'sections shown'],[ids.filter(i=>D.stats[i][g]).length+' / '+ids.length,'donors assayed for '+g]];
  caption=ref?'Provisional Lrmp and Peg10 labels follow Supplementary Figure 5. Values are ln(1 + reported signal × ROI area / 100). This adult reference is independent of the four MERFISH donors.':um?'WT1 and WT2 share a UMAP. WT3 and P56 each have their own fit. Distances between separate embeddings have no meaning.':flat?'The vertical axis shows local depth rank. Each third has been expanded for visibility. Horizontal positions follow the tissue x coordinate. Use physical mode to inspect the curvature and scale.':stretch?'Measured tissue x and y ordered as acquired. The y axis is stretched to fill the plot. The bar measures horizontal distance only.':'Equal aspect ratio in the tissue plane. WT3 is sagittal. Coordinates and angle vary by specimen.';
  if(stretch)warn('Expanded tissue view uses a different vertical scale for each panel. Use physical coordinates for distance estimates.');
  if(ref)warn('The Figure 4 and Supplementary Figure 5 files interchange Lrmp and Peg10 headers. Ndst4 and Trib2 agree.');
  if(!ref&&!depth)caption+=' Colour shows '+normLabel+'. Compare bands within each donor because the gene panels differ.';
 }
 if(view==='dot'){
  heading='WT CA1 · marker expression';sub='By donor and inferred depth band';
  const genes=panel.length?panel:[g],n=genes.length,x=175,ww=(W-x-30)/n,dy=Math.max(26,(H-160)/(3*ids.length)),metric=v('dotmetric'),mx=Math.min(dy*.46,ww*.45,rad*2.7),testOn=test==='sign';
  const data=genes.map(k=>ids.flatMap(i=>{
   const a=raw(i,k),vals=[[],[],[]];if(a)D.cells[i].forEach((r,z)=>vals[band(r)].push(norm(r,a[z])));
   return vals.map((t,b)=>[D.donors[i],B[b],k,t.length||null,a?avg(t):null,a?pct(t):null]);
  }));
  rows=[['donor','band','gene','cells','mean_log','detected_pct','colour_value',...(testOn?['nonzero_donors','sign_p']:[])]];
  if(legend){
   const z=['z','local'].includes(metric);T(20,top+4,z?(metric==='local'?'Within-donor z':'Gene z-score'):metric==='mean'?'Mean log RNA':'Detected',f*.88);
   scale(177,top+3,Math.min(180,W*.21),z?'−2':'0',z?'2':metric==='pct'?'100%':cap,z?[c.D,c.bg,c.S]:[c.low,c.high]);
   [.1,.5,1].forEach((p,i)=>{const a=W-279+95*i;dot(a,top-3,mx*Math.sqrt(p),c.high);T(a+mx+4,top+2,(p*100)+'%',f*.78)});
   top+=42;
  }
  let y=top+8;
  ids.forEach((i,q)=>{
   const yy=y+q*3*dy;if(q%2===0)R(12,yy,W-26,3*dy,mix(c.bg,c.wire,.07));
   T(22,yy+1.5*dy+5,D.donors[i],f,c.ink,'start',true);
   B.forEach((k,b)=>{let ty=yy+(b+.5)*dy;T(x-9,ty+5,k,f*.88,bc[b],'end',true,0,x-85);if(grid)L(x,ty,W-30,ty,c.wire,.7,'',.3)});
   if(q)L(14,yy,W-18,yy,c.wire,1,'',.55)
  });
  const end=y+dy*3*ids.length;
  genes.forEach((k,l)=>{
   const u=x+(l+.5)*ww,values=data[l].map(a=>a[4]).filter(Number.isFinite),m=avg(values),sd=Math.sqrt(avg(values.map(a=>(a-m)**2)))||1,sig=signTest(k,ids);
   if(grid)L(u,y,u,end,c.wire,.7,'',.25);
   data[l].forEach((a,b)=>{
    const vals=data[l].slice(3*Math.floor(b/3),3*Math.floor(b/3)+3).map(t=>t[4]),local=avg(vals),sdL=Math.sqrt(avg(vals.map(t=>(t-local)**2)))||1;
    const yy=y+(b+.5)*dy,val=a[3]===null?null:metric==='mean'?a[4]:metric==='z'?(a[4]-m)/sd:metric==='local'?(a[4]-local)/sdL:a[5];
    rows.push([...a,val,...(testOn?sig:[])]);
    if(val===null){T(u,yy+5,'×',f,c.wire,'middle');return}
    const col=['z','local'].includes(metric)?mix(mix(c.bg,c.wire,.17),val<0?c.D:c.S,Math.abs(val)/2):mix(c.low,c.high,val/(metric==='mean'?cap:100));
    if(a[5])dot(u,yy,mx*Math.sqrt(a[5]/100),col,a.slice(0,3).join(' · ')+' · '+fixed(a[5],1)+'% · mean '+fixed(a[4],3));
   });
   T(u+3,end+19,k,f,c.ink,'end',true,-54,124);
   if(testOn)T(u,end+136,sig[1]==null?'NA':score(sig[1]),f*.84,c.ink,'middle',false,0,ww-3)
  });
  if(testOn)T(x-8,end+136,'Sign test P',f*.84,c.ink,'end');
  frame(x,y,n*ww,end-y);bottom=end+(testOn?161:139);
  metrics=[[genes.length,'genes'],[ids.length,'WT donors'],['×','not assayed'],['Area','% detected']];
  caption='Dot area shows the fraction of cells with detected RNA. Empty positions mean zero detections. × means the panel lacks the gene. '+(metric==='local'?'Colours standardise each gene across three band means within each donor. Even a small difference can yield a large z-score. ':metric==='z'?'Colours standardise each gene across all displayed band means. ':metric==='mean'?'Colour shows mean log expression. ':'Colour shows detection percentage. ')+(['z','local'].includes(metric)?'Low and high z-score colours follow the deep and superficial controls. ':'')+(testOn?notes.sign:'');
 }

