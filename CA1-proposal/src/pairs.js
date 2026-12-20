 if(view==='spatial'||view==='profile'){
  const profile=view==='profile',metric=profile&&v('metric')==='pct',data=[],all=[],nBins=10;
  heading=g+'  /  '+(profile?'WT radial profiles':v('unit')==='donor'?'WT donor pairs':'WT section pairs');sub='Within-donor spatial comparison';
  rows=[['donor','gene','section',profile?'rank_bin_center':'band','n_cells','mean_log','detected_pct','donor_S_minus_D',...(test?['sign_n','sign_p']:[])]];
  const sig=signTest(g,ids);
  ids.forEach(i=>{
   const counts=raw(i,g);if(!counts){warn(D.donors[i]+' · '+g+' not assayed.');return}
   const pairs=sections[i].map(s=>{
    const a=seq(profile?nBins:3).map(()=>[]);
    D.cells[i].forEach((r,z)=>{if(r[0]===s)a[profile?Math.floor(nBins*r[3]):band(r)].push(norm(r,counts[z]))});
    const p=a.map((t,b)=>{
     if(!t.length)return null;
     rows.push([D.donors[i],g,s,profile?(b+.5)/nBins:B[b],t.length,avg(t),pct(t),D.stats[i][g][0],...(test?sig:[])]);return metric?pct(t):avg(t)
    });
    const val=profile?p:[p[0],p[2]];all.push(...val.filter(Number.isFinite));return [...val,'Section '+s]
   });
   data.push({i,pairs});
  });
  const byMouse=!profile&&v('unit')==='donor',original=data.slice();
  if(byMouse&&data.length){
   const pp=data.map(({i,pairs})=>[avg(pairs.map(r=>r[0])),avg(pairs.map(r=>r[1])),D.donors[i]]);
   rows=[['donor','gene','deep_section_mean','superficial_section_mean','S_minus_D',...(test?['sign_n','sign_p']:[])],...pp.map(([d,s,id])=>[id,g,d,s,s-d,...(test?sig:[])])];
   data.splice(0,data.length,{i:0,pairs:pp});all.length=0;all.push(...pp.flatMap(a=>a.slice(0,2)));
  }
  const n=data.length;
  if(!n)noData(g+' was not assayed in the selected MERFISH panels.');
  else{
   const x0=96,ww=(W-x0-22)/n,y=top+55,h=H-140,upper=metric?100:Math.max(.05,...all)*1.10,Y=vertical(x0,y,ww*n,h,0,upper,metric?'Detected cells (%)':'Mean log expression');
   data.forEach(({i,pairs},q)=>{
    const x=x0+ww*q;if(q)L(x,y-20,x,y+h,c.wire,.7);
    T(x+ww*.5,y-30,byMouse?'WT  ·  '+pairs.length+' donors':D.donors[i]+'  ·  '+pairs.length+' sections',f,c.ink,'middle',true,0,ww*.96);
    if(profile){
     const X=b=>x+ww*(.08+.84*b/(nBins-1));
     if(grid)for(let k of [1/3,2/3])L(x+ww*(.08+.84*k),y,x+ww*(.08+.84*k),y+h,c.wire,1,'4 4');
     const series=[...pairs,seq(nBins).map(b=>avg(pairs.map(r=>r[b]).filter(Number.isFinite)))];
     series.forEach((t,k)=>{
      const final=k===pairs.length;
      for(let b=0;b<nBins;b++){
       if(!Number.isFinite(t[b]))continue;
       if(b&&wire&&Number.isFinite(t[b-1]))L(X(b-1),Y(t[b-1]),X(b),Y(t[b]),final?c.high:c.wire,final?2.5:1,'',final?1:.56);
       dot(X(b),Y(t[b]),rad*(final?1:.58),final?c.high:c.wire,(final?'Mean':t[nBins])+' · '+fixed(t[b]),final?alpha:alpha*.5)
      }
     });
    }else{
     pairDots(pairs,x+.22*ww,x+.78*ww,Y,c.D,c.S,Math.min(ww*.3,87));
     T(x+ww*.5,y-7,byMouse?'Mean of sections within each donor':'S − D   '+fixed(D.stats[i][g][0],3),f*.84,c.ink,'middle')
    }
    for(let b of [0,2])T(x+ww*(b?.77:.23),y+h+26,B[b],f*.9,bc[b],'middle',true,0,ww*.44);
   });
   if(test)T(W/2,y+h+58,'Donor sign test    '+signLabel(g),f,c.ink,'middle',true);
   bottom=y+h+(test?85:55);
   metrics=original.map(({i})=>[fixed(D.stats[i][g][0],3),D.donors[i]+' · mean S − D']);
   caption=profile?'Ten equal rank intervals from deep to superficial. Small points show individual sections. Large points show their unweighted mean. '+(metric?'':'Expression is '+normLabel+'.'):(byMouse?'Each pair represents one donor. The mean is calculated across sections. ':'Each pair represents one tissue section. ')+'Boxplots display the median, quartiles and whiskers to 1.5 IQR. Section means use '+normLabel+'. S − D is the average within-section contrast. '+(test?notes.sign:'Sections from the same donor are repeated observations.');
  }
 }
 if(view==='mouse'){
  const diff=v('comparison')==='diff';
  heading=g+'  /  P60 mouse pairs';sub=diff?'Within-mouse contrasts':'Deep and superficial pseudobulks';
  if(!j?.[16])noData('No paired counts for '+g+' in the study.');
  else{
   const a=j[16],counts=j[17],delta=D.mouse.map((u,k)=>a[k+12]-a[k]),ps=[flip(delta.slice(0,6)),flip(delta.slice(6))];
   rows=[['mouse','genotype','shared_partition','gene','deep_UMI','superficial_UMI','deep_log2norm','superficial_log2norm','S_minus_D','paired_delta','interaction_q','sign_flip_p_within_genotype'],...D.mouse.map((u,k)=>[u,k<6?'WT':'cKO',D.included[k],g,counts[k],counts[k+12],a[k],a[k+12],delta[k],j[4],j[7],ps[+(k>=6)]])];
   const vs=diff?delta:a,lo=Math.min(...vs),hi=Math.max(...vs),pad=Math.max(.12,(hi-lo)*.125),x=110,w=W-x-34,y=top+46,h=H-144;
   const lower=diff?Math.min(lo-pad,0):Math.max(0,lo-pad),upper=diff?Math.max(0,hi+pad):hi+pad,Y=vertical(x,y,w,h,lower,upper,diff?'Superficial − deep (log₂)':'log₂(1 + normalised count)');
   if(diff){
    if(grid)L(x,Y(0),x+w,Y(0),c.ink,1,'5 4');
    const bw=w*.15;['WT','cKO'].forEach((k,i)=>{
     let X=x+w*(.25+i*.5),col=i?c.KO:c.WT;
     if(['both','box'].includes(v('kind')))box(X,Y,delta.slice(i*6,i*6+6),col,bw);
     seq(6).forEach(b=>{let m=b+i*6;dot(X+(b-2.5)*Math.min(14,bw/7),Y(delta[m]),rad,col,D.mouse[m]+' · '+fixed(delta[m],3))});
     T(X,y+h+26,k,f,col,'middle',true);T(X,y-14,'Mean  '+fixed(i?j[14]:j[13]),f,c.ink,'middle')
    })
   }else{
    L(x+w/2,y,x+w/2,y+h,c.wire,.9);
    ['WT','cKO'].forEach((k,i)=>{
     const x1=x+w*(i*.5+.115),x2=x+w*(i*.5+.385);
     T((x1+x2)/2,y-14,k+'  ·  6 mice',f*1.1,i?c.KO:c.WT,'middle',true);
     pairDots(seq(6).map(b=>{let m=b+6*i;return[a[m],a[m+12],D.mouse[m]]}),x1,x2,Y,c.D,c.S,Math.min(110,w*.135));
     T(x1,y+h+26,B[0],f,c.D,'middle',true,0,w*.21);T(x2,y+h+26,B[2],f,c.S,'middle',true,0,w*.21)
    })
   }
   bottom=y+h+48;
   if(test){
    T(W/2,bottom+16,test==='flip'?'Paired sign flip    WT P '+score(ps[0])+'     cKO P '+score(ps[1]):'Genotype × sublayer     Δ '+fixed(j[4])+'     BH q '+score(j[7]),f,c.ink,'middle',true);
    bottom+=46
   }
   metrics=[[fixed(j[0]),'Superficial log₂FC'],[fixed(j[1]),'Deep log₂FC'],[fixed(j[4]),'Paired interaction Δ'],[pv(j[7]),'Interaction BH q']];
   caption=(diff?'Each point shows one mouse’s superficial minus deep log expression. Genotype groups are independent.':'A line joins the two sublayers from one mouse when enabled. Boxplots show medians, quartiles and 1.5 IQR whiskers.')+' The paired model uses raw counts. Its coefficient can differ from subtracting the two separate frozen estimates. '+(notes[test]||'');
   if(g==='Satb2')warn('Residual Satb2 RNA can include exons retained after conditional deletion. Counts alone cannot measure functional protein.');
  }
 }
 if(view==='interactions'||view==='components'){
  const cmp=view==='components',genes=panel.length?panel:[g],idx=test==='subset'?8:4,qidx=test==='limma'?12:idx+3;
  heading=cmp?'P60 · individual cluster effects':'P60 · genotype × sublayer';sub=cmp?'cKO / WT log₂ fold change':test==='subset'?'Shared sequencing partition':'Paired DESeq2 model';
  const lines=genes.flatMap(k=>{
   if(cmp)return D.clusters.filter(r=>r[0]===k).sort((a,b)=>['C1','C5','C2','C3'].indexOf(a[1])-['C1','C5','C2','C3'].indexOf(b[1]));
   const a=D.genes[k];return a?.[16]?[[k,test==='subset'?'subset':'full',a[idx],a[idx+1],a[idx+2],a[qidx]]]:[]
  });
  const missing=genes.filter(k=>!lines.some(r=>r[0]===k));if(missing.length)warn('No saved fit for '+missing.join(', ')+'.');
  if(!lines.length)noData('Choose a gene with a saved fit.');
  else{
   rows=[['gene',cmp?'cluster':'model','log2FC','low95','high95',test==='limma'?'limma_BH_q':'DESeq2_BH_q'],...lines];
   const max=Math.max(1,...lines.flatMap(r=>r.slice(3,5).map(a=>Math.abs(a))))*1.06,xx=180,w=W-xx-(test?215:100),X=a=>xx+(a/max+1)*w/2,y=top+26,dy=Math.max(cmp?25:32,(H-124)/lines.length),end=y+dy*lines.length;
   for(let b=-2;b<=2;b++){
    let t=max*b/2;if(grid||!b)L(X(t),y,X(t),end,b?c.wire:c.ink,b?.7:1.1,'',b?.36:1);
    T(X(t),end+24,fixed(t,1),f*.86,c.ink,'middle')
   }
   T(xx+w+65,y-10,'Effect',f*.85,c.ink,'end',true);if(test)T(W-25,y-10,'BH q',f*.85,c.ink,'end',true);
   lines.forEach(([k,cl,e,l,u,q],b)=>{
    const t=y+dy*(b+.5),color=cmp?(['C1','C5'].includes(cl)?c.D:c.S):e>=0?c.S:c.D;
    if((cmp?genes.indexOf(k):b)%2)R(15,t-dy/2,W-30,dy,c.wire,'none',.065);
    T(23,t+5,k,f*.93,c.ink,'start',!cmp,0,cmp?102:145);if(cmp)T(155,t+5,cl,f*.88,color,'end',true);
    if(e!=null){
     if(l!=null&&u!=null)L(X(l),t,X(u),t,color,2.1);
     dot(X(e),t,rad,color,k+' · '+fixed(e,3)+' ['+fixed(l)+', '+fixed(u)+']')
    }
    T(xx+w+65,t+5,fixed(e),f*.86,c.ink,'end');if(test)T(W-25,t+5,score(q),f*.84,c.ink,'end',q!=null&&q<threshold)
   });
   frame(xx,y,w,end-y);
   T(xx+w/2,end+55,cmp?'cKO / WT log₂ fold change':'Δ log₂FC  ·  superficial − deep',f,c.ink,'middle',true,0,w+100);bottom=end+80;
   caption=(cmp?'Blue and red use the deep and superficial settings. Estimates are cluster-specific.':'Positive values indicate a more positive response on the superficial side. Negative values indicate a more positive response on the deep side.')+' Bars show 95% confidence intervals. '+(notes[test]||'');
   metrics=cmp?[[lines.length,'cluster fits'],[unique(lines.map(r=>r[0])).length,'genes']]:[[13347,'paired estimates'],[247,'full q < 0.05'],[145,'also pass in subset'],[136,'also pass limma']];
  }
 }

