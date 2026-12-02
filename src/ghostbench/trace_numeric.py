"""Isolated double-precision TRACE kernels; the installed upstream module is untouched."""

import importlib.util
import json
from pathlib import Path

import numpy as np
from tracehmm import TRACE

from .registry import digest
from .trace_compat import BoundedTRACE

ROOT = Path(__file__).resolve().parents[2]
BUILD = ROOT / '.tools/trace-f64'
_KERNEL = None


def kernel():
    global _KERNEL
    if _KERNEL is None:
        record = json.loads((BUILD / 'build.json').read_text())
        path = BUILD / record['binary']
        if digest(path) != record['binary_sha256']:
            raise ValueError('Float64 TRACE binary was altered')
        spec = importlib.util.spec_from_file_location('trace_utils_f64', path)
        _KERNEL = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_KERNEL)
    return _KERNEL


def backend_record():
    record = json.loads((BUILD / 'build.json').read_text())
    kernel()
    return record


class Float64TRACE(BoundedTRACE):
    """Same HMM/EM updates; double local arithmetic and a 1e-12 open boundary."""

    def __init__(self, probability_epsilon=1e-12):
        super().__init__()
        self.probability_epsilon = probability_epsilon

    def forward_algo(self, p=1e-2, q=1e-2, emissions=None):
        return kernel().forward_algo_product(
            es=np.ascontiguousarray(self.emissions if emissions is None else emissions),
            p=p, q=q, pi0=self.pi0)

    def backward_algo(self, p=1e-2, q=1e-2, emissions=None):
        return kernel().backward_algo_product(
            es=np.ascontiguousarray(self.emissions if emissions is None else emissions), p=p, q=q)

    def update_transitions(self, *args, **kwargs):
        values = np.asarray(TRACE.update_transitions(self, *args, **kwargs), dtype=float)
        if not np.isfinite(values).all() or (values < -1e-8).any() or (values > 1+1e-8).any():
            raise RuntimeError(f'Invalid double-precision TRACE transitions: {values}')
        bounded = np.clip(values, self.probability_epsilon, 1-self.probability_epsilon)
        self.transition_boundary_repairs += int(np.count_nonzero(values != bounded))
        return tuple(bounded)


def make_hmm(config):
    name = config.get('trace_numeric_backend', 'pinned-float32-bounded')
    if name == 'pinned-float32-bounded':
        return BoundedTRACE()
    if name != 'float64-audited':
        raise ValueError(f'Unknown TRACE numerical backend: {name}')
    record = backend_record()
    if config.get('trace_binary_sha256') != record['binary_sha256']:
        raise ValueError('Requested TRACE backend fingerprint does not match the local build')
    epsilon = config.get("trace_probability_epsilon", 1e-12)
    if epsilon not in {1e-12, 1e-6}:
        raise ValueError("Unspecified TRACE boundary setting")
    return Float64TRACE(epsilon)
