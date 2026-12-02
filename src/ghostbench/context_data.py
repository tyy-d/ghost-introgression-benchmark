"""Paired contexts derived from one independent parent simulation."""

import json
from pathlib import Path

import numpy as np
import tskit

from .io import write_json
from .registry import digest
from .simulation import generate


def clip_intervals(frame, left, right):
    selected = frame[(frame.end > left) & (frame.start < right)].copy()
    selected['start'] = selected.start.clip(lower=left)-left
    selected['end'] = selected.end.clip(upper=right)-left
    return selected.reset_index(drop=True)


def crop_tree_sequence(ts, left, right):
    """Do not simplify: preserve leaf IDs and migration truth while shifting coordinates."""
    if not 0 <= left < right <= ts.sequence_length:
        raise ValueError('Crop must lie inside the source sequence')
    outside = [site.id for site in ts.sites() if not left <= site.position < right]
    tables = ts.delete_sites(outside).dump_tables()
    edges = tables.edges.copy()
    keep = (edges.right > left) & (edges.left < right)
    tables.edges.set_columns(left=np.maximum(edges.left[keep], left)-left,
        right=np.minimum(edges.right[keep], right)-left, parent=edges.parent[keep], child=edges.child[keep])
    migrations = tables.migrations.copy()
    keep = (migrations.right > left) & (migrations.left < right)
    tables.migrations.set_columns(left=np.maximum(migrations.left[keep], left)-left,
        right=np.minimum(migrations.right[keep], right)-left, node=migrations.node[keep],
        source=migrations.source[keep], dest=migrations.dest[keep], time=migrations.time[keep])
    tables.sites.position = tables.sites.position-left
    tables.sequence_length = right-left
    tables.sort()
    result = tables.tree_sequence()
    if not np.array_equal(ts.samples(), result.samples()):
        raise ValueError('Cropping changed leaf order')
    return result


def prepare_parent(config, output):
    """Cache identity includes seeds; no rejection based on realized ancestry."""
    output = Path(output)
    record_path = output / 'dataset.json'
    if record_path.exists():
        record = json.loads(record_path.read_text())
        if record['config'] != config:
            raise ValueError('Parent dataset configuration changed')
        for name, expected in record['hashes'].items():
            if digest(output / name) != expected:
                raise ValueError(f'Altered parent dataset: {name}')
        return record
    if output.exists() and any(output.iterdir()):
        raise ValueError('Incomplete parent simulation requires a new attempt directory')
    generate(config, output)
    ts = tskit.load(output / 'truth/ancestry.trees')
    crop_tree_sequence(ts, config['focal_start'], config['focal_end']).dump(output / 'truth/focal.trees')
    files = [str(path.relative_to(output)) for path in output.rglob('*') if path.is_file()]
    record = {'status': 'complete', 'config': config, 'hashes': {name: digest(output / name) for name in files}}
    write_json(record_path, record)
    return record
