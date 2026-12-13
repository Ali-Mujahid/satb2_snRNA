from pathlib import Path
import hashlib,sys,json
dest=Path(sys.argv[1])
dest.mkdir(exist_ok=False,parents=True)
for k,cat in json.loads(Path('index.json').read_text()).items():
 out=dest/k;out.mkdir()
 for name,h in cat['hashes'].items():
  if hashlib.sha256((Path(k)/name).read_bytes()).hexdigest()!=h:raise ValueError(name)
 for code,parts in cat['files'].items():
  with (out/(code+('' if k=='results' else '.bin'))).open('xb') as f:
   for file,start,n in parts:
    b=(Path(k)/file).read_bytes()[start:start+n]
    if len(b)!=n:raise ValueError(code)
    f.write(b)
