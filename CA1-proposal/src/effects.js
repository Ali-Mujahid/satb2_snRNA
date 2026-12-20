 if(view==='scatter'||view==='agreement'){
  const same=view==='agreement',cross=v('cross'),d=num('detect'),names=parse(v('labels')),data=[];
  heading=same?'WT · agreement across assays':'P60 · deep and superficial effects';
  sub=same?'Superficial minus deep within WT':'Frozen cKO / WT log₂ fold change';
  if(same){
   if(cross==='orig')D.archive.filter(r=>Math.min(r[3],r[4])>=d).forEach(r=>data.push([r[0],r[1],r[2],Math.min(r[3],r[4])]));
   else for(const [k,[y,p]] of Object.entries(D.stats[+cross])){let x=D.genes[k]?.[13];if(x!=null&&p>=d)data.push([k,x,y,p])}
   rows=[['gene','study_WT_S_minus_D','reference_S_minus_D','min_detected_pct'],...data];
  }else{
   for(let [k,a] of Object.entries(D.genes))if(a[0]!=null&&a[1]!=null)data.push([k,a[1],a[0],a[3],a[2]]);
   rows=[['gene','deep_log2FC','superficial_log2FC','deep_padj','superficial_padj'],...data]
  }
  const hi=b=>Math.ceil(Math.max(.1,...data.map(a=>Math.abs(a[b])))*11)/10,rx=same?hi(1):num('zoom'),ry=same?hi(2):rx;
  const w=Math.min(W-180,H-116),x=(W-w)/2+18,y=top+18,X=a=>x+w/2+a*w/(2*rx),Y=a=>y+w/2-a*w/(2*ry),titleX=same?'Study WT · S − D (log₂)':'Deep · log₂(cKO / WT)',titleY=same?'MERFISH '+(cross==='orig'?'WT1–2':D.donors[+cross])+' · S − D (ln)':'Superficial · log₂(cKO / WT)';
  for(let b=-2;b<=2;b++){
   const k=b*rx/2,t=b*ry/2;
   if(grid||!b){L(X(k),y,X(k),y+w,c.wire,b?.75:1,'',b?.4:1);L(x,Y(t),x+w,Y(t),c.wire,b?.75:1,'',b?.4:1)}
   T(X(k),y+w+21,+fixed(k,2),f*.85,c.ink,'middle');T(x-9,Y(t)+5,+fixed(t,2),f*.85,c.ink,'end')
  }
  T(x+w/2,y+w+50,titleX,f,c.ink,'middle',true,0,w+45);T(x-62,y+w/2,titleY,f,c.ink,'middle',true,-90,w+60);
  if(!same&&wire)L(x,y+w,x+w,y,c.ink,1.3,'6 4');
  const inside=data.filter(a=>Math.abs(a[1])<=rx&&Math.abs(a[2])<=ry),pass=p=>p!=null&&p<threshold;
  const level=r=>names.includes(r[0])?4:same?(r[1]*r[2]>0?1:2):test?(+pass(r[3])+2*pass(r[4])):0;
  const colors=same?[c.zero,c.both,c.S,c.D,c.ink]:[test?c.zero:c.high,c.D,c.S,c.both,c.ink],used=[];
  inside.sort((a,b)=>level(a)-level(b)).forEach(r=>{
   const [k,u,t]=r,a=level(r),xx=X(u),yy=Y(t);
   dot(xx,yy,a===4?rad*1.35:rad,colors[a],k+'   ('+fixed(u,3)+', '+fixed(t,3)+')',a===4?1:alpha);
   if(a===4){
    let h=Math.max(y+8,Math.min(y+w-10,yy-15)),dir=xx>x+w*.62?-1:1;
    for(let i=0;i<24&&used.some(p=>Math.abs(p[0]-xx)<100&&Math.abs(p[1]-h)<f+2);i++)h=yy+(i%2?-1:1)*(18+Math.floor(i/2)*(f+3));
    h=Math.max(y+10,Math.min(y+w-5,h));used.push([xx,h]);
    if(wire)L(xx,yy,xx+dir*11,h-5,c.ink,.8);
    const tw=Math.min(120,k.length*f*.56);
    R(dir>0?xx+12:xx-16-tw,h-f,tw+4,f+4,c.bg,'none',.94);
    T(xx+dir*14,h,k,f*.94,c.ink,dir===1?'start':'end',true,0,120)
   }
  });
  frame(x,y,w,w);bottom=y+w+76;
  if(legend&&(same||test)){
   const labels=same?['Same sign','Opposite or zero']:['No call','Deep only','Superficial only','Both'];
   labels.forEach((s,i)=>{const a=W*.1+i*W*.83/labels.length;dot(a,bottom,5,colors[i+(same?1:0)],'',1);T(a+11,bottom+5,s,f*.9)});bottom+=33
  }
  let miss=names.filter(k=>!inside.some(r=>r[0]===k));if(miss.length)warn('Outside the displayed range or unavailable in this comparison — '+miss.join(', ')+'.');
  if(same){
   const rank=a=>{const s=a.map((t,i)=>[t,i]).sort((a,b)=>a[0]-b[0]),r=[];for(let i=0;i<s.length;){let j=i+1;while(j<s.length&&s[j][0]===s[i][0])j++;for(let k=i;k<j;k++)r[s[k][1]]=(i+j-1)/2-(s.length-1)/2;i=j}return r};
   const a=rank(data.map(r=>r[1])),b=rank(data.map(r=>r[2])),mul=(a,b)=>avg(a.map((x,i)=>x*b[i])),rho=mul(a,b)/Math.sqrt(mul(a,a)*mul(b,b));
   metrics=[[data.length,'genes'],[data.filter(r=>r[1]*r[2]>0).length,'same direction'],[fixed(rho,3),'Spearman ρ']];
   caption='Each point is a gene. The study axis uses mouse log₂ contrasts and the spatial axis uses within-section mean log contrasts. Different technologies limit magnitude comparisons. Detection thresholds apply to every selected spatial donor.';
  }else{
   let shared=data.filter(a=>pass(a[3])&&pass(a[4]));
   metrics=[[data.length,'paired frozen effects'],[inside.length,'visible'],...(test?[[shared.length,'significant in both'],[shared.filter(a=>a[1]*a[2]>0).length,'concordant calls']]:[])];
   caption='The diagonal marks equal saved effects. A gene passing a threshold in one layer alone does not demonstrate a genotype × sublayer interaction. Use Paired test for that question. Tabular data include points outside the current zoom.';
  }
 }
 if(view==='ish'){
  heading='Allen P56 · whole CA1';sub='Single-gene in situ hybridisation';
  const a=D.ish.slice().sort((a,b)=>a[0].localeCompare(b[0])),x=169,w=(W-267)/2,y=top+53,h=Math.max(29,(H-130)/a.length);
  rows=[['gene','experiment','donor','sex','density','energy','source'],...a];
  ['Expression density','Expression energy'].forEach((name,b)=>{
   const u=x+b*(w+38),max=Math.max(...a.map(r=>r[4+b]));T(u,y-20,name,f,c.ink,'start',true);
   a.forEach((r,k)=>{
    const yy=y+h*(k+.5),n=r[b+4],px=u+(w-62)*n/max;
    if(!b){T(16,yy+4,r[0],f*.88,c.ink,'start',true);T(88,yy+4,r[1],f*.71)}
    if(wire)L(u,yy,px,yy,c.wire,1.2);dot(px,yy,rad,b?c.high:c.D,r[0]+' · '+n);
    T(px+rad+6,yy+4,fixed(n,b?2:4),f*.78);
   });frame(u,y,w+8,h*a.length)
  });
  bottom=y+h*a.length+25;metrics=[[a.length,'experiments'],[unique(a.map(r=>r[2])).length,'donors'],[unique(a.map(r=>r[0])).length,'genes']];
  caption='Each row is a separate coronal ISH experiment. For each probe, the dots show CA1 expression density and energy. Probe sensitivities vary. Use the experiment links to examine the tissue.';
  warn('Whole CA1 measurements cannot resolve deep versus superficial expression. Separate ISH experiments do not fill missing MERFISH values.');
  links=a.map(r=>'<a target="_blank" rel="noopener" href="'+esc(r[6])+'">'+esc(r[0]+' #'+r[1])+'</a>').join(' ');
 }
 if(test){T(W/2,bottom+13,(view==='scatter'?'Calls at ':'* ')+(test==='flip'||test==='sign'?'Unadjusted P':'BH q')+' < '+threshold+'  ·  '+testOptions[view][testOptions[view].indexOf(test)+1],f*.84,c.ink,'middle');bottom+=37}
 const displayTitle=view===mode&&v('title').trim()||heading;
 if(title)T(22,31,displayTitle,f*1.35,c.ink,'start',true,0,W-44);
 const svg='<svg xmlns="http://www.w3.org/2000/svg" width="'+W+'" height="'+Math.ceil(bottom)+'" viewBox="0 0 '+W+' '+Math.ceil(bottom)+'" font-family="Arial, Helvetica, sans-serif" role="img" aria-label="'+esc(displayTitle)+'"><title>'+esc(displayTitle)+'</title><desc>'+esc(sub+'. '+warning+' '+caption)+'</desc><rect width="100%" height="100%" fill="'+c.bg+'"/><g aria-hidden="true">'+body.join('')+'</g></svg>';
 return {svg,heading,rows,metrics,links,warning,caption,view}
}

