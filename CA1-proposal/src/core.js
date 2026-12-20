'use strict';
const $=id=>document.getElementById(id), v=id=>$(id).value, on=id=>$(id).checked, num=id=>+v(id);
const esc=s=>String(s??'').replace(/[<>&"']/g,k=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'}[k]));
const fixed=(x,n=2)=>Number.isFinite(x)?x.toFixed(n):'NA', pv=x=>x==null?'NA':x===0?'<1e−300':x<.001?x.toExponential(2):fixed(x,3);
const avg=a=>a.reduce((b,c)=>b+c,0)/a.length, pct=a=>100*a.filter(x=>x>0).length/a.length, bound=x=>Math.max(0,Math.min(x,1));
const unique=a=>Array.from(new Set(a)), seq=n=>Array.from({length:n},(_,i)=>i);
const views={map:'Spatial maps',dot:'Marker dots',spatial:'Section pairs',profile:'Depth profiles',umap:'UMAP',mouse:'Mouse pairs',scatter:'Layer effects',interactions:'Paired test',components:'Cluster effects',agreement:'WT agreement',laminar:'Laminar atlas',ish:'P56 ISH'};
const palette={low:['Low','#72c8bc'],high:['High','#004d55'],zero:['Zero','#dce2e7'],D:['Deep','#287bb8'],S:['Superficial','#d12e4b'],mid:['Middle','#dfa052'],WT:['WT','#206f80'],KO:['cKO','#ae487d'],both:['Shared','#3b917f'],wire:['Lines','#839aab'],ink:['Text','#193545'],bg:['Paper','#ffffff']};
const names=Object.keys(D.ids).sort(), lookup=new Map(names.flatMap(g=>[[g.toLowerCase(),g],[D.ids[g].toLowerCase(),g]]));
const getName=n=>lookup.get(n.trim().toLowerCase()), parse=s=>unique(s.split(/[,;\n]+/).map(x=>x.trim()).filter(Boolean).map(x=>getName(x)||x)).slice(0,14);
const donors=()=>({all:[0,1,2,3],a:[3],z:[0,1,2],orig:[0,1]})[v('who')]||[num('who')];
const donor=i=>['WT1 · coronal','WT2 · coronal','WT3 · sagittal','P56 · 638850'][i], sections=D.cells.map(c=>unique(c.map(r=>r[0])).sort((a,b)=>a-b));
const band=r=>r[3]<1/3?0:r[3]>2/3?2:1, raw=(i,g)=>{const a=D.spatial[i][g];if(!Array.isArray(a))return null;const t=new Float64Array(D.cells[i].length);for(let j=0;j<a.length;j+=2)t[a[j]]=a[j+1];return t};
const norm=(r,n)=>Math.log1p(1000*n/r[5]), normLabel='ln(1 + counts per 1,000 panel transcripts)';
function signTest(g,ids){
 const a=ids.map(i=>D.stats[i][g]?.[0]).filter(x=>Number.isFinite(x)&&x!==0),n=a.length;
 if(n<2)return [n,null];
 const k=a.filter(x=>x>0).length, m=Math.min(k,n-k);let count=1,z=1;
 for(let j=1;j<=m;j++){z=z*(n-j+1)/j;count+=z}
 return [n,Math.min(1,2*count/(2**n))];
}
function flip(a){
 let total=0;for(let j=0;j<2**a.length;j++)if(Math.abs(avg(a.map((x,k)=>j>>k&1?x:-x)))>=Math.abs(avg(a))-1e-10)total++;
 return total/(2**a.length);
}
function rgb(c){return [1,3,5].map(i=>parseInt(c.slice(i,i+2),16))}
function mix(a,b,t){const p=rgb(a),q=rgb(b);return '#'+p.map((x,i)=>Math.round(x+(q[i]-x)*bound(t)).toString(16).padStart(2,'0')).join('')}
const testOptions={dot:['sign','Exact donor sign test'],spatial:['sign','Exact donor sign test'],mouse:['paired','Paired DESeq2 · BH q','flip','Within-genotype sign flip'],scatter:['frozen','Separate fits · BH q'],components:['component','Cluster fit · BH q'],interactions:['paired','Paired DESeq2 · BH q','subset','Shared partition · BH q','limma','Limma check · BH q']};
const notes={sign:'Two-sided, one mean contrast per donor. Zero and missing contrasts excluded. With ≤4 donors, the minimum possible P is 0.125. Unadjusted, exploratory.',flip:'Two-sided exact sign flips of the six paired log differences in each genotype. Exploratory, unadjusted. This tests the bands within a genotype.',paired:'Saved DESeq2 genotype × sublayer interaction, BH-adjusted across genes. Δ = superficial minus deep log₂(cKO/WT).',subset:'Same paired model in the shared sequencing subset. Six WT and three cKO mice also contribute to the full fit.',limma:'Saved limma sensitivity q for the paired contrast. Effect and interval remain the full DESeq2 estimates.',component:'BH-adjusted cKO versus WT test per cluster. Differences in significance do not test differences between clusters.',frozen:'Saved adjusted P from each frozen layer fit. The diagonal is descriptive.'};
let gene='St18',mode='map',last;
function figure(view,test=''){
 const ids=donors(),g=gene,j=D.genes[g],panel=parse(v('panel')),W=num('width'),H=num('height'),f=num('font'),rad=num('radius'),alpha=num('opacity')/100,threshold=num('threshold'),cap=Math.max(.05,num('cap'));
 const c=Object.fromEntries(Object.keys(palette).map(k=>[k,v('c'+k)])),B=[v('deep')||'Deep','Middle',v('sup')||'Superficial'],bc=[c.D,c.mid,c.S];
 const grid=on('grid'),wire=on('showlines'),legend=on('legend'),title=on('titles'),stroke=on('outline'),body=[];
 let top=title?60:25,bottom=H,heading=views[view],sub='',warning='',caption='',metrics=[],rows=[],links='',tags=[];
 function T(x,y,s,size=f,color=c.ink,anchor='start',bold=false,angle=0,max=0){
  if(max)size=Math.min(size,max/(Math.max(1,String(s).length)*.56));
  body.push('<text x="'+x+'" y="'+y+'" font-size="'+size+'" fill="'+color+'" text-anchor="'+anchor+'"'+(bold?' font-weight="700"':'')+(angle?' transform="rotate('+angle+' '+x+' '+y+')"':'')+'>'+esc(s)+'</text>');
 }
 function L(x,y,X,Y,color=c.wire,w=1,dash='',op=1){body.push('<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+color+'" stroke-width="'+w+'" opacity="'+op+'" '+(dash?'stroke-dasharray="'+dash+'"':'')+'/>')}
 function R(x,y,w,h,fill,border='none',op=1){body.push('<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+fill+'" stroke="'+border+'" opacity="'+op+'"/>')}
 function dot(x,y,r,fill,label='',opacity=alpha){body.push('<circle cx="'+(+x).toFixed(2)+'" cy="'+(+y).toFixed(2)+'" r="'+(+r).toFixed(2)+'" fill="'+fill+'" fill-opacity="'+opacity+'"'+(stroke?' stroke="'+c.ink+'" stroke-width=".6"':'')+'>'+(label?'<title>'+esc(label)+'</title>':'')+'</circle>')}
 function frame(x,y,w,h){if(on('frame'))R(x,y,w,h,'none',c.ink)}
 function scale(x,y,w,min,max,colors=[c.low,c.high]){
  body.push('<defs><linearGradient id="ramp'+body.length+'">'+colors.map((k,i)=>'<stop offset="'+i/(colors.length-1)+'" stop-color="'+k+'"/>').join('')+'</linearGradient></defs>');
  R(x,y-10,w,10,'url(#ramp'+(body.length-1)+')');T(x-6,y,min,f*.86,c.ink,'end');T(x+w+6,y,max,f*.86);
 }
 function score(x){return x==null?'NA':pv(x)+(x<threshold?' *':'')}
 function warn(s){warning+=(warning?' ':'')+s}
 function noData(msg){warn(msg);T(W/2,top+90,msg,f,c.ink,'middle',false,0,W-50);bottom=top+180}
 function vertical(x,y,w,h,lo,hi,label){
  const Y=t=>y+h-h*(t-lo)/(hi-lo||1);
  for(let k=0;k<=4;k++){const a=lo+(hi-lo)*k/4,b=Y(a);if(grid)L(x,b,x+w,b,c.wire,.7,'',.32);T(x-10,b+4,fixed(a,hi-lo>10?0:hi-lo>1?1:2),f*.84,c.ink,'end')}
  L(x,y,x,y+h);L(x,y+h,x+w,y+h);frame(x,y,w,h);T(x-62,y+h/2,label,f*.91,c.ink,'middle',false,-90,h+45);return Y
 }
 function box(x,Y,values,col,bw){
  const a=values.slice().sort((x,y)=>x-y),q=p=>{let k=(a.length-1)*p;return a[Math.floor(k)]+(a[Math.ceil(k)]-a[Math.floor(k)])*(k%1)};
  const l=q(.25),u=q(.75),iq=1.5*(u-l),p=a.filter(k=>k>=l-iq&&k<=u+iq),min=Y(p[0]),max=Y(p[p.length-1]);
  L(x,min,x,max,col,1.4);for(let y of [min,max])L(x-bw/4,y,x+bw/4,y,col,1.4);
  R(x-bw/2,Y(u),bw,Y(l)-Y(u),mix(c.bg,col,.15),col);L(x-bw/2,Y(q(.5)),x+bw/2,Y(q(.5)),col,2.4)
 }
 function signLabel(k){const [n,p]=signTest(k,ids);return 'n='+n+'   P '+score(p)}
 function pairDots(a,x1,x2,Y,k1,k2,bw,individual=false){
  const boxOn=['both','box'].includes(v('kind')),connect=wire&&['lines','both'].includes(v('kind'))&&!individual;
  if(boxOn){box(x1,Y,a.map(r=>r[0]),k1,bw);box(x2,Y,a.map(r=>r[1]),k2,bw)}
  const jitter=i=>(i-(a.length-1)/2)*Math.min(10,bw*.8/a.length);
  if(connect)a.forEach(([u,t],i)=>L(x1+jitter(i),Y(u),x2+jitter(i),Y(t),c.wire,1.5,'',.76));
  a.forEach(([u,t,s,b],i)=>{dot(x1+jitter(i),Y(u),rad,k1,s+' · '+fixed(u,3));dot(x2+jitter(i),Y(t),rad,k2,(b||s)+' · '+fixed(t,3))});
 }

