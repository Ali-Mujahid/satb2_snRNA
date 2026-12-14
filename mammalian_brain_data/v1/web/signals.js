const species4=['human','macaque','marmoset','mouse'];
const metrics={SATB2_pct:'RNA · positive (%)',expected_percent_500:'RNA · expected at 500 counts (%)',mean_signal:'ATAC · promoter signal',observed:'Methyl-3C · observed contacts',ratio:'Methyl-3C · observed / expected'};
const unique=a=>[...new Set(a)];
function setupSignals(){
 options('sigSp',species4.map(s=>[s,speciesName(s)]));options('sigCell',unique(T.M1_overlay.map(x=>x.cell)).sort().map(k=>[k,k.replaceAll('_',' ')]),'L2_3_IT');
 $('sigSp').onchange=$('sigCell').onchange=signals;
 options('metric',Object.entries(metrics));$('metric').onchange=heat;
 options('paired',[['Multiome','Same-barcode RNA and ATAC'],['Multiome_sensitivity','Marker and depth checks'],['ATAC_peaks','Sorted tissue peaks'],['M1_rank','Motor cortex rank agreement']]);$('paired').onchange=pairs
}
function line(values,field,num,color){
 if(!values.length)return '<p class="note">No profile available for this class.</p>';
 let pts=values.map(q=>[q[field],q[num]]).sort((a,b)=>a[0]-b[0]),max=Math.max(.001,...pts.map(x=>x[1]||0)),bound=Math.max(...pts.map(x=>Math.abs(x[0])));
 let xy=(x,y)=>[275+215*x/bound,129-107*y/max],s='<svg class="profile" viewBox="0 0 510 161" role="img" aria-label="Profile by distance"><g font-family="sans-serif" font-size="12" fill="#466375">';
 for(let p of [0,.5,1]){let y=xy(0,p*max)[1];s+='<path stroke="#d7e2e8" d="M56 '+y+'H493"/><text x="50" y="'+(y+4)+'" text-anchor="end">'+fmt(p*max)+'</text>'}
 s+='<path d="M275 12 V129" stroke="#688c9b" stroke-dasharray="4 4"/>';
 for(let x of [-bound,0,bound])s+='<text x="'+xy(x,0)[0]+'" y="151" text-anchor="middle">'+(x?x+' kb':'Anchor')+'</text>';
 let prev=null;for(let [x,y] of pts){if(y==null){prev=null;continue}let a=xy(x,y);
 if(prev&&!(num==='obs_exp'&&prev[0]<275&&a[0]>275))s+='<path d="M'+prev.join(' ')+'L'+a.join(' ')+'" fill="none" stroke="'+color+'" stroke-width="2"/>';
 s+='<circle cx="'+a[0]+'" cy="'+a[1]+'" r="2.6" fill="'+color+'"><title>'+x+' kb · '+plain(y)+'</title></circle>';prev=a}
 return s+'</g></svg>'
}
let matrixSeq=0;
async function signals(){
 const turn=++matrixSeq,sp=val('sigSp'),cell=val('sigCell'),same=r=>r.species===sp&&r.cell===cell;
 const info=T.M1_overlay.find(same)||{},contact=T.M1_contacts.find(q=>same(q)&&q.central),signal=T.M1_signal.find(q=>same(q)&&q.assay==='ATAC'&&q.window==='union');
 html('locus','<div class="summary"><span><b>'+pct(info.SATB2_pct)+'</b> RNA positive</span><span><b>'+plain(info.mean_signal)+'</b> ATAC signal</span><span><b>'+plain(info.observed)+'</b> contacts</span><span><b>'+plain(info.ratio)+'</b> observed / expected</span></div><p class="note">'+esc(contact?.assembly||signal?.assembly)+' · Start at '+plain(contact?.tss??signal?.anchor)+' bp · '+(info.n?count(info.n)+' RNA nuclei':'RNA class unavailable')+'. Summaries align source classes across assays. They do not measure all layers in the same nucleus.</p>');
 const a=T.M1_ATAC_profiles.filter(same).map(r=>({...r,kb:r.offset_500bp/2})),b=T.M1_contact_profiles.filter(same);
 html('tracks','<h3>ATAC accessibility near the promoter</h3><div class="note">Signal in 500 bp intervals · ±10 kb</div>'+line(a,'kb','signal','#007b77')+'<h3>Promoter contact profile</h3><div class="note">Local observed / expected · 25 kb bins out to 1 Mb</div>'+line(b,'distance_kb','obs_exp','#be5328')+'<p class="note">The summary above uses 50–500 kb. Signal units are track-specific. Contact enrichment alone cannot identify a regulatory loop.</p><div class="row">'+btn('downloads/M1_ATAC_profiles.tsv','↓ ATAC profiles')+btn('downloads/M1_contact_profiles.tsv','↓ Contact profiles')+'</div>');
 heat();pairs();generic('loops',T.HiC_loop_calls,['view','assembly','all_calls','within_500kb','body','promoter']);
 html('contact','<div class="row"><h3>Motor cortex · methyl-3C</h3>'+btn('downloads/Contact_matrices.zip','↓ 78 matrices')+'</div><p class="note">Observed counts · 3 Mb interval · 25 kb bins</p><div id="matrixSlot"></div>');
 if(!contact||contact.status!=='observed'){html('matrixSlot','<p>Contact data unavailable for this species and source class. Choose another class.</p>');return}
 try{
 const obj=(await unpack('matrices.bin'))[sp+'_'+cell];if(turn!==matrixSeq)return;
 if(!obj)throw Error('Missing local matrix');const {start,chrom,values}=obj;
 html('matrixSlot','<canvas class="matrix" id="hic" width="600" height="600" aria-label="Observed chromosomal contact heatmap"></canvas><div class="strip"><span>0</span><i class="legendbar" style="background:linear-gradient(90deg,#f9f8f2,#f4c18c,#d44737,#54234a)"></i><span>'+count(Math.max(...values))+' counts · log colour</span></div><p class="note" id="coord"></p><div class="row"><span class="note">Blue lines mark the SATB2 bin.</span><button id="matrixCSV" class="quiet">↓ Matrix CSV</button></div>');
 const m=$('hic'),ctx=m.getContext('2d'),max=Math.max(...values),scale=['#f9f8f2','#f4c18c','#d44737','#54234a'],z=Array.from({length:120},()=>[]);let i=0;
 for(let r=0;r<120;r++)for(let c=r;c<120;c++){let v=z[c][r]=z[r][c]=values[i++];ctx.fillStyle='rgb('+ramp(scale,Math.log1p(v)/Math.log1p(max)).join(',')+')';ctx.fillRect(c*5,r*5,5,5);ctx.fillRect(r*5,c*5,5,5)}
 let x=(contact.bin_start-start)/25000*5+2.5;
 ctx.strokeStyle='#006da9';ctx.lineWidth=1.6;ctx.beginPath();ctx.moveTo(x,0);ctx.lineTo(x,600);ctx.moveTo(0,x);ctx.lineTo(600,x);ctx.stroke();
 const label=chrom+' · '+count(start)+'–'+count(start+3000000)+' bp. Hover for bin counts.';$('coord').textContent=label;
 m.onpointermove=e=>{const b=m.getBoundingClientRect(),x=Math.floor(120*(e.clientX-b.left)/b.width),y=Math.floor(120*(e.clientY-b.top)/b.height);
 if(z[y]?.[x]!=null)$('coord').textContent=chrom+' · '+count(start+25000*x)+' × '+count(start+25000*y)+' bp · '+count(z[y][x])+' contacts'};
 m.onpointerleave=()=>{$('coord').textContent=label};
 $('matrixCSV').onclick=()=>csv([[chrom+'_bin_start',...z.map((_,j)=>start+25000*j)],...z.map((r,j)=>[start+25000*j,...r])],sp+'_'+cell+'_25kb')
 }catch(e){if(turn===matrixSeq)html('matrixSlot','Could not display the matrix. '+esc(e.message))}
}
function heat(){
 const k=val('metric'),cells=unique(T.M1_overlay.map(r=>r.cell)),data=cells.map(c=>[c,...species4.map(s=>T.M1_overlay.find(v=>v.species===s&&v.cell===c)?.[k]??null)]);
 const max=Math.max(...data.flatMap(r=>r.slice(1)).filter(v=>v!=null));
 table('heat',['Source class',...species4.map(speciesName)],data,(v,i,j)=>{
  if(!j)return '<td><button class="bare" data-select="'+esc(v)+'">'+esc(v)+'</button></td>';
  if(v==null)return '<td>–</td>';let f=v/max;
  return '<td style="background:rgb('+ramp(['#f3f8f9','#aed9d9','#3a929f','#0f405e'],f).join(',')+');color:'+(f>.66?'white':'#153547')+'">'+plain(v)+'</td>'
 });
 $('heat').querySelectorAll('button').forEach(el=>el.onclick=()=>{$('sigCell').value=el.dataset.select;signals();$('sigCell').scrollIntoView({block:'center'})});
 $('heatnote').textContent='Select a class to load its tracks. Dashes indicate no data. '+({mean_signal:'Mean across merged ±1 kb RefSeq promoter windows. Cross-study track amplitudes are uncalibrated.',ratio:'Local distance-matched ratio. Low counts can make this value unstable.',observed:'Observed paired contacts at 50–500 kb. Sequencing depth varies.',expected_percent_500:'Expected fraction positive after sampling 500 counts in eligible profiles.'}[k]||'Values are percentages among all measured profiles for that label.')
}
function pairs(){
 const k=val('paired'),d=T[k];
 const columns={Multiome:['species','cell','n','SATB2_pct','atac_pct','both_pct'],Multiome_sensitivity:['species','unit','cell','restriction','n','detected','multi','accessible','both','multi_both'],ATAC_peaks:['species','assembly','fraction','gsm','peaks','locus_50kb','body','promoter'],M1_rank:['measure','first','second','n_classes','spearman']};
 $('pairnote').textContent={Multiome:'43,925 paired cortical nuclei in total. Both requires RNA and an ATAC count in a promoter-overlapping peak in the same barcode.',Multiome_sensitivity:'Counts by library. Multi requires ≥2 RNA counts. Marker restrictions are unavailable in rabbit. Both counts nuclei carrying both RNA and a promoter peak count.',ATAC_peaks:'Number of published ATAC peaks overlapping the indicated intervals. The sorted fractions are distinct from the motor cortex tracks.',M1_rank:'Descriptive Spearman correlations across the same measured classes. Mean signal is promoter ATAC. Ratio is distance-matched contact enrichment.'}[k];
 generic('pairtable',d,columns[k])
}
const heads={cell:'Cell type',view:'Dataset',n:'Profiles',p:'P',q:'Adjusted P',species:'Species',n_classes:'Classes',median_pp:'Median Δ (pp)',difference_pp:'Difference (pp)',age_max:'Oldest (y)',age_min:'Youngest (y)',rho:'Spearman ρ',median_pct:'Median (%)',n1:'First n',n2:'Second n',all_calls:'All calls',within_500kb:'Locus ±500 kb',median_EAE:'EAE median (%)',median_Ctrl:'Control median (%)',SATB2_pct:'SATB2 (%)',atac_pct:'ATAC (%)',both_pct:'Both (%)',gsm:'Sample'};
function generic(id,d,fields){table(id,fields.map(k=>heads[k]||capital(k)),d.map(r=>fields.map(k=>r[k])))}
const families={
 PFC_tests:['Primate prefrontal cortex · cell types','Exact paired Wilcoxon tests of excitatory minus comparator detection. All denotes the 16 pooled donors. Species-specific tests have four donors each.'],
 Age_tests:['Rhesus macaque · age across regions','Spearman correlations of animal age and percent positive. Three of 72 comparisons pass q < 0.05. Sex-adjusted rank tests are reported separately. Unknown region indicates a source view without a regional field.'],
 Age_sensitivity_summary:['Rhesus macaque · age sensitivity','Post hoc checks in the three selected populations. Rho two uses a minimum of two counts. Associations weakened under this threshold.'],
 EAE_tests:['Marmoset · EAE versus controls','Exact differences in mean animal percentages by tissue and cell type. WM denotes white matter and GM denotes grey matter. Only two control animals were available.'],
 EAE_lesion_pairs:['Marmoset · paired lesions','Within-animal T2 lesion minus normal-appearing tissue. Exact paired sign flips.'],
 Rat_tests:['Rat amygdala · exposure groups','First group minus second group, in percentage points. The groups represent naive animals and low or high addiction-like behaviour in males.']
};
function tests(){let k=val('family'),d=[...T[k]],fields=Object.keys(d[0]);if(fields.includes('q'))d.sort((a,b)=>(a.q??2)-(b.q??2));$('testnote').textContent=families[k][1];generic('testtable',d,fields);$('testcsv').onclick=()=>csv([fields,...d.map(r=>fields.map(f=>r[f]))],k)}
let figKey='1',preview;
function setupOther(){
 options('family',Object.entries(families).map(([k,v])=>[k,v[0]]),'Age_tests');$('family').onchange=tests;
 html('figTabs',Object.keys(data.legends).map(k=>'<button data-fig="'+k+'">Fig. '+k+'</button>').join(''));
 $('figTabs').querySelectorAll('button').forEach(b=>b.onclick=()=>loadFigure(b.dataset.fig))
}
async function loadFigure(key){
 figKey=key;const path='figures/Figure_'+key,[title,caption]=data.legends[key];
 $('figTabs').querySelectorAll('button').forEach(b=>b.classList.toggle('chosen',b.dataset.fig===key));
 $('figTag').textContent='Figure '+key+' · continued';$('figTitle').textContent=title;$('figText').textContent=caption;
 html('figureLinks',btn(path+'.pdf','↓ Complete figure PDF','')+['pdf','svg','png'].map(k=>btn(path+'_continued.'+k,'↓ New panels · '+k.toUpperCase())).join(''));
 html('figPreview','<p>Checking image…</p>');try{
 const bytes=await resource(path+'_continued.png');if(figKey!==key)return;
 if(preview)URL.revokeObjectURL(preview);preview=URL.createObjectURL(new Blob([bytes],{type:'image/png'}));
 html('figPreview','<a href="'+preview+'" target="_blank" rel="noopener"><img src="'+preview+'" alt="'+esc(title)+'"></a>')
 }catch(e){if(figKey===key)html('figPreview','Image unavailable. '+esc(e.message))}
}
function sourcePage(){
 table('coverage',['Taxon','RNA','Score','ATAC','3C','Loops'],T.Coverage.map(r=>[speciesName(r.taxon),r.RNA,r.Score,r.ATAC,r['3C'],r.Loops]),(v,i,j)=>j?'<td style="color:'+(v?'#007475':'#bdc9cd')+'" aria-label="'+(v?'Available':'Unassessed')+'">'+(v?'●':'–')+'</td>':'<td>'+esc(v)+'</td>');
 html('downloads',Object.keys(ASSETS).filter(k=>k.startsWith('downloads/')).sort().map(k=>btn(k,'↓ '+k.split('/')[1].replaceAll('_',' '))).join(''));
 table('studies',['Dataset','Provider','Source link','Profiles','Content'],data.studies.map(r=>[r.view,r.provider,[r.accession,r.link],r.profiles==null?'–':count(r.profiles),r.notes]),(v,i,j)=>j===2?'<td><a href="'+esc(v[1])+'" target="_blank" rel="noopener">'+esc(v[0])+' ↗</a></td>':'<td>'+esc(v)+'</td>')
}
start().catch(e=>{fail(e);html('mapMsg','Unavailable. Reload the page to retry.')});
