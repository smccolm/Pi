"""Package runtime, editable sources, report, datasets and tests."""
import hashlib,json,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
TARGET=ROOT.parent/'Pi_Atlas_v1.zip'

def selected(p):
    rel=p.relative_to(ROOT)
    if any(x in rel.parts for x in ['__pycache__','research']):return False
    if p.suffix in ['.pyc','.log','.aux','.out','.toc','.xdv']:return False
    if rel.parts[0]=='results' and p.name.startswith('ui_') and p.suffix=='.png':return False
    return p.is_file() and p.name!='MANIFEST_SHA256.json'

files=sorted(p for p in ROOT.rglob('*') if selected(p))
manifest={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
(ROOT/'MANIFEST_SHA256.json').write_text(json.dumps(manifest,indent=2))
files.append(ROOT/'MANIFEST_SHA256.json')
with zipfile.ZipFile(TARGET,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for p in files:z.write(p,Path('Pi_Atlas')/p.relative_to(ROOT))
with zipfile.ZipFile(TARGET) as z:
    assert z.testzip() is None
print(f'{TARGET}: {len(files)} files, {TARGET.stat().st_size:,} bytes')
