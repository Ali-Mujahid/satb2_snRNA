from pathlib import Path
import zlib,sys,hashlib,zipfile
p=Path(__file__).resolve().parent
root=p.parent
out=Path(sys.argv[1]).resolve()
js='\n'.join((p/(s+'.js')).read_text() for s in ['core','maps','pairs','effects','ui'])
vendor=root.parent/'site'/'vendor'
html=(p/'layout.html').read_text().replace('/*VENDOR*/',(vendor/'fflate.min.js').read_text()).replace('/*DATA*/',(out/'viewer.json').read_text()).replace('/*APP*/',js)
assert html.lower().count('</script>')==3
b=html.encode()
(out/'CA1-proposal.html').write_bytes(b)
with zipfile.ZipFile(root/'downloads'/'Offline.zip','w',zipfile.ZIP_DEFLATED) as z:
 z.writestr('CA1-proposal.html',b)
 z.write(vendor/'fflate.LICENSE','fflate.LICENSE')
a=zlib.compress(b,8)
(root/'atlas.bin').write_bytes(a)
print('bytes',len(a),'sha256',hashlib.sha256(a).hexdigest())

