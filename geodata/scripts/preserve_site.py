"""Compare complete input trees and the Phase 1 workflow before and after generation."""
from pathlib import Path
import hashlib
import sys
from site_coordinates import ROOT, OUT, read, require, write


def snapshot():
    groups = {"legacy":[ROOT.parent/"models"], "raw":[ROOT/"raw"],
              "phase1":[ROOT/"README.md",ROOT/"site_config.json",
                        *(ROOT/"scripts"/p for p in ("kg_names.csv","inspect_site.py",
                                                    "site_maps.py","verify_site.py")),
                        *(p for p in (ROOT/"processed").iterdir() if p.name!="phase2")]}
    result = {}
    for key,paths in groups.items():
        h = hashlib.sha256()
        files = sorted(f for p in paths for f in (p.rglob("*") if p.is_dir() else [p]) if f.is_file())
        for path in files:
            h.update(str(path.relative_to(ROOT.parent)).encode()+b"\0")
            with path.open("rb") as file:
                h.update(hashlib.file_digest(file,"sha256").digest())
        result[key] = dict(files=len(files),sha256=h.hexdigest())
    return result


if __name__=="__main__":
    mode,filename = sys.argv[1:]
    current = snapshot()
    if mode=="before":
        write(Path(filename),current)
    elif mode=="after":
        before = read(filename)
        require(current==before,"Protected input digest changed")
        write(OUT/"preservation.json",dict(before=before,after=current,identical=True))
        print("Protected input hashes agree")
