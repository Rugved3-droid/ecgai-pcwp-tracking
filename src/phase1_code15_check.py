"""CODE-15% parts 0-2 integrity before Phase 1 / threshold setting.
For each part: md5 of the zip vs Zenodo; CRC32 and size of the extracted hdf5 vs the zip's central directory;
hdf5 opens read-only and the tracings / exam_id datasets have matching length.
Usage: .venv/Scripts/python -I src/phase1_code15_check.py <project root>
"""
import sys, hashlib, zipfile, zlib
from pathlib import Path
import h5py

R = Path(sys.argv[1]); C = R / "data/raw/code15"
MD5 = {0: "2bed0dc753d16beef8c2f7627e2b6ea4", 1: "b32446cdb93247d07550509a204a061d", 2: "e2862a75eeb6245b148c6c520245c0e0"}
lines, ok_all = [], True
for k, ref in MD5.items():
    z = C / f"exams_part{k}.zip"; h = hashlib.md5()
    with open(z, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    md5_ok = h.hexdigest() == ref
    info = [i for i in zipfile.ZipFile(z).infolist() if i.filename.endswith(".hdf5")][0]
    x = C / f"part{k}" / Path(info.filename).name; crc = 0
    with open(x, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): crc = zlib.crc32(b, crc)
    size_ok, crc_ok = x.stat().st_size == info.file_size, crc == info.CRC
    with h5py.File(x, "r") as f:
        shp, nid = f["tracings"].shape, len(f["exam_id"])
    ok = md5_ok and size_ok and crc_ok and shp[0] == nid
    ok_all &= ok
    lines.append(f"part{k}: zip md5 {'OK' if md5_ok else 'MISMATCH'}; extracted {x.name} size {'OK' if size_ok else 'MISMATCH'} "
                 f"({x.stat().st_size} vs {info.file_size}); CRC32 {'OK' if crc_ok else 'MISMATCH'}; tracings {shp}, exam_id {nid} -> {'PASS' if ok else 'FAIL'}")
lines.append("ALL PASS" if ok_all else "FAILURE")
print("\n".join(lines)); (R / "results/phase1_code15_check.txt").write_text("\n".join(lines) + "\n")
