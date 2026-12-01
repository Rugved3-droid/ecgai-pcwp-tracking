import sys,zipfile,os
from pathlib import Path
z,out=Path(sys.argv[1]),Path(sys.argv[2]); out.mkdir(); n=0
with zipfile.ZipFile(z) as f:
    assert f.testzip() is None
    for i in f.infolist():
        p=(out/i.filename).resolve(); assert str(p).startswith(str(out.resolve())), i.filename
        if len(sys.argv)>3 and sys.argv[3] in i.filename: continue
        f.extract(i,out); n+=1
print(z.name,n)
