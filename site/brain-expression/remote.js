function showFailure(e){
 let p=document.getElementById('load')||document.createElement('p');
 p.textContent='Please reload in a current browser. '+e.message;
 if(!p.parentElement)document.body.prepend(p)
}
/* Each pack is fetched from the version recorded alongside the site. */
dataReady.then(()=>{
const base=window.atlasBase,manifest=window.atlasFiles;
const hex=b=>Array.from(new Uint8Array(b),n=>n.toString(16).padStart(2,'0')).join('');
let lastFile,lastBytes;
async function get(kind,file){
 const url=base+kind+'/'+file;
 if(lastFile===url)return lastBytes;
 for(let attempt=0;attempt<3;attempt++){
  try{
   const r=await fetch(url);
   if(!r.ok)throw Error('HTTP '+r.status);
   const b=new Uint8Array(await r.arrayBuffer());
   if(hex(await crypto.subtle.digest('SHA-256',b))!==manifest[kind].hashes[file])throw Error('File did not pass checksum verification');
   lastFile=url;lastBytes=b;return b;
  }catch(e){if(attempt===2)throw e;await new Promise(r=>setTimeout(r,1200*(1+attempt)))}
 }
}
async function load(kind,code,progress){
 const list=manifest[kind].files[code];
 if(!list)throw Error('No file is available for '+code);
 const buf=new Uint8Array(list.reduce((t,e)=>t+e[2],0));
 let o=0;
 for(const [file,start,n] of list){
  const chunk=await get(kind,file);
  if(start+n>chunk.length)throw Error('Incomplete file');
  buf.set(chunk.subarray(start,start+n),o);o+=n;
  if(progress)progress(Math.round(o*100/buf.length));
 }
 return buf;
}
window.loadPack=async(kind,code)=>{
 const data=await load(kind,code),cut=data.indexOf(10);
 const info=JSON.parse(new TextDecoder().decode(data.subarray(0,cut)));
 if(info.code!==code||cut<1)throw Error('Dataset key mismatch');
 return (kind==='map'?satb2Receive:satb2Genes)(info,data.subarray(cut+1));
};
document.addEventListener('click',async e=>{
 const el=e.target.closest('a[data-file]');if(!el)return;e.preventDefault();
 if(el.getAttribute('aria-busy')==='true')return;
 const f=el.dataset.file,txt=el.textContent;
 try{
  el.setAttribute('aria-busy','true');el.textContent='Preparing '+txt+'…';
  const data=await load('results',f,x=>el.textContent='Downloading '+txt+' · '+x+'%');
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([data]));a.download=f;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),20000);
  el.textContent=txt;
 }catch(err){el.textContent='Retry '+txt+' · '+err.message}
 finally{el.removeAttribute('aria-busy')}
});
for(let el of document.querySelectorAll('img[data-file]')){
 load('results',el.dataset.file).then(bytes=>{el.src=URL.createObjectURL(new Blob([bytes],{type:'image/png'}))}).catch(e=>{el.alt+=' · Figure could not load. '+e.message});
}
}).catch(showFailure);
