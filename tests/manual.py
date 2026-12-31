"""An installed consumer can follow local guide links without Node or the checkout."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics.coverage import manual

docs = Path(__file__).resolve().parents[1]/"docs"
with TemporaryDirectory() as tmp:
    def cli(*args):
        return subprocess.run([sys.executable,"-BI","-m","os_photonics",*args],cwd=tmp,
                              env=dict(os.environ,PATH=""),text=True,capture_output=True)
    pages = json.loads(cli("--manual").stdout)
    assert pages==manual()==sorted(f.name for f in docs.glob("*.md"))
    print(len(pages))
    hits = json.loads(cli("--find","process_table.reheat").stdout)
    hit = next(h for h in hits if h["filename"]=="process_cells.md")
    content = cli("--manual",hit["filename"]).stdout
    assert content==(docs/hit["filename"]).read_text(encoding="utf8")
    assert "process_table.reheat" in content.splitlines()[hit["line"]-1]
    assert manual(query="相干") and manual(query="RIN")==manual(query="rin")
    assert cli("--manual","../README.md").returncode!=0
