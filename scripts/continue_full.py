"""Continue the frozen local campaign after science, preserving one budget ledger."""
import json
import shutil
import sys
import time
from pathlib import Path

from ghostbench.context_launch import reproduce_context
from ghostbench.io import run_command, write_json

root=Path('results/full-local-v5')
root.mkdir(exist_ok=True)
progress=root/'progress.json'
write_json(progress,{'stage':'waiting-for-scientific-matrix'})
end=time.monotonic()+4*3600
while not (root/'completion.json').exists():
    if time.monotonic()>end:
        raise TimeoutError('Scientific-stage supervisor wait expired; inspect workers')
    time.sleep(5)
completion=json.loads((root/'completion.json').read_text())
if completion['status']!='complete':
    raise ValueError('Incomplete primary matrix; preserve failures before downstream claims')
write_json(progress,{'stage':'native-repair-and-screening'})
remaining=43200-json.loads((root/'budget.json').read_text())['elapsed_seconds']
try:
    run_command([sys.executable,'scripts/run_repaired_singer.py'],root/'native-stage.log',timeout=min(7200,remaining-1800))
except Exception as error:
    if not (root/'singer/summary.json').exists():
        write_json(root/'singer/summary.json',{'status':'unresolved','inferred_performance_claimed':False,'note':str(error)})
write_json(progress,{'stage':'independent-reproduction'})
reproduce_context(root,Path('work/archie-anopheles/model.rds'),budget_seconds=43200)
for name in ['audit.json','sensitivity.tsv','focal_features.json']:
    destination=root/'audit'/name
    destination.parent.mkdir(exist_ok=True)
    shutil.copy2(Path('results/context-v4/audit')/name,destination)
write_json(root/'audit/reuse.json',{'source':'results/context-v4/audit','basis':'Same isolated numerical backend and focal-coordinate implementation; biological size multiplier does not change numerical kernels','new_numerical_audit_claimed':False})
write_json(progress,{'stage':'report-export'})
run_command([sys.executable,'-m','ghostbench.full_report'],root/'report-stage.log',timeout=1800)
write_json(progress,{'stage':'portable-results'})
run_command([sys.executable,'scripts/package_context.py','--root',str(root),'--destination','reports/full-local-v5','--expected-parents','80','--budget-seconds','43200'],root/'packaging-stage.log',timeout=1800)
write_json(progress,{'stage':'acceptance-checks'})
run_command([sys.executable,'scripts/verify_context.py','--root',str(root),'--destination','reports/full-local-v5','--budget-seconds','43200'],root/'verification-stage.log',timeout=900)
run_command([sys.executable,'scripts/export_native_evidence.py'],root/'native-evidence-export.log',timeout=120)
write_json(progress,{'stage':'complete','primary_parents':80,'native_status':json.loads((root/'singer/summary.json').read_text())['status']})
