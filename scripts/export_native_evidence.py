"""Distribute compact native repair evidence, excluding ARGs and binaries."""
import shutil
from pathlib import Path

from ghostbench.io import write_json
from ghostbench.registry import digest

root=Path('results/full-local-v5/singer')
destination=Path('reports/full-local-v5/evidence/native')
files=set(root.rglob('*.command.json')) | set(root.rglob('statistics.tsv')) | set(root.rglob('attempts.json'))
files.update(root/name for name in ['upstream-regression.log','regression.log','sanitizer-replay/attempt-0.log','summary.json'])
records={}
for source in sorted(files):
    if not source.exists():
        continue
    relative=source.relative_to(root)
    target=destination/relative
    if target.suffix=='.log':
        target=target.with_suffix('.txt')
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(source,target)
    records[str(target.relative_to(destination))]={'source':str(source),'sha256':digest(source)}
write_json(destination/'index.json',{'files':records,'raw_arg_files_included':False,'compiled_binaries_included':False})
