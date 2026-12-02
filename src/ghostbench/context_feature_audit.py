"""Verify focal TRACE summaries are unchanged before HMM context fitting."""

from pathlib import Path

import numpy as np
import tskit

from .io import write_json
from .registry import validate_complete


def audit_focal_features(root):
    from tracehmm.extract_cli import get_data

    root=Path(root)
    results=[]
    for scenario in ['null','intermediate']:
        data={label:validate_complete(root/'pairs/pilot'/scenario/'0'/label)[0] for label in ['short','long']}
        arrays={}
        for label,path in data.items():
            ts=tskit.load(path/'truth/ancestry.trees')
            tables=ts.dump_tables()
            tables.migrations.clear()
            tables.nodes.population=np.full(tables.nodes.num_rows,tskit.NULL,dtype=np.int32)
            tables.populations.clear()
            arrays[label]=get_data(tables.tree_sequence(),list(range(20)),1000000,1000)[0]
        focal=arrays['long'][:,450:550]
        short=arrays['short']
        passed=bool(np.allclose(focal,short,rtol=1e-12,atol=1e-6))
        results.append({'scenario':scenario,'passed':passed,
            'maximum_absolute_summary_difference':float(np.max(np.abs(focal-short))),
            'relative_tolerance':1e-12,'absolute_tolerance':1e-6,
            'note':'Same coalescent summaries on the focal bases before fitting; only surrounding HMM context changes'})
    report={'status':'passed' if all(row['passed'] for row in results) else 'failed','checks':results}
    write_json(root/'audit/focal_features.json',report)
    if report['status']!='passed':
        raise ValueError('Focal TRACE extraction changed with context; investigate before interpretation')
    return report
