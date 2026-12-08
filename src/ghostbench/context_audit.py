"""Build and check float64 TRACE against independent log-space HMM recursions."""

import json
import platform
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from .io import run_command, write_json
from .registry import digest

ROOT = Path(__file__).resolve().parents[2]


def build(output, timeout):
    import Cython

    from .trace_numeric import BUILD
    BUILD.mkdir(parents=True, exist_ok=True)
    source = ROOT / 'vendor/trace/tracehmm/trace_utils.pyx'
    text = source.read_text()
    old = 'cdef float p_i, q_i, cur_emission0, cur_emission1'
    if text.count(old) != 2:
        raise ValueError('Pinned TRACE source does not contain exactly the expected two declarations')
    patched = text.replace(old, 'cdef double p_i, q_i, cur_emission0, cur_emission1')
    existing = BUILD / 'build.json'
    if existing.exists():
        import hashlib
        record = json.loads(existing.read_text())
        binary = BUILD / record['binary']
        if (record['source_sha256'] == digest(source) and record['patched_source_sha256'] == hashlib.sha256(patched.encode()).hexdigest()
                and binary.exists() and digest(binary) == record['binary_sha256']):
            return record
    path = BUILD / 'trace_utils_f64.pyx'
    path.write_text(patched)
    (BUILD / 'setup.py').write_text('import sys\nfrom pathlib import Path\nsys.path.append(str(Path(sys.base_prefix) / "lib" / ("python"+str(sys.version_info.major)+"."+str(sys.version_info.minor)) / "site-packages"))\nfrom setuptools import setup, Extension\nfrom Cython.Build import cythonize\nimport numpy\nsetup(ext_modules=cythonize([Extension("trace_utils_f64", ["trace_utils_f64.pyx"], include_dirs=[numpy.get_include()])], compiler_directives={"language_level":3,"profile":False}))\n')
    run_command([sys.executable, 'setup.py', 'build_ext', '--inplace'], Path(output) / 'build.log', cwd=BUILD, timeout=timeout)
    binaries = list(BUILD.glob('trace_utils_f64*.so'))
    if len(binaries) != 1:
        raise ValueError('Expected exactly one compiled double-precision extension')
    record = {'source_sha256': digest(source), 'patched_source_sha256': digest(path),
        'binary': binaries[0].name, 'binary_sha256': digest(binaries[0]),
        'change': 'Only two float32 local declarations changed to double; module renamed for isolation',
        'python': platform.python_version(), 'platform': platform.platform(), 'cython': Cython.__version__}
    write_json(BUILD / 'build.json', record)
    return record


def reference(emissions, p, q, pi0):
    """Independent unscaled log-space forward/backward, two states."""
    transitions = np.log([[1-p, p], [q, 1-q]])
    forward = np.empty_like(emissions)
    forward[:, 0] = np.log([pi0, 1-pi0])+emissions[:, 0]
    for index in range(1, emissions.shape[1]):
        forward[:, index] = emissions[:, index]+logsumexp(forward[:, index-1, None]+transitions, axis=0)
    backward = np.zeros_like(emissions)
    for index in range(emissions.shape[1]-2, -1, -1):
        backward[:, index] = logsumexp(transitions+emissions[None, :, index+1]+backward[None, :, index+1], axis=1)
    joint = forward+backward
    return np.exp(joint-logsumexp(joint, axis=0)), float(logsumexp(forward[:, -1]))


def audit(output, timeout=2400):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    record = build(output, timeout)
    from .trace_numeric import kernel
    module = kernel()
    rng = np.random.default_rng(6000000)
    results = []
    for length in [2, 7, 100, 1000]:
        for p, q, pi0 in [(0.01, 0.1, 0.95), (1e-12, 1-1e-12, 0.99), (0.4, 0.8, 0.3)]:
            emissions = np.ascontiguousarray(rng.normal(-5, 8, (2, length)))
            expected, likelihood = reference(emissions, p, q, pi0)
            alphas, _, actual_likelihood = module.forward_algo_product(emissions, p, q, pi0)
            betas, _, _ = module.backward_algo_product(emissions, p, q)
            joint = alphas+betas
            actual = np.exp(joint-logsumexp(joint, axis=0))
            error = float(np.max(np.abs(actual-expected)))
            ll_error = abs(float(actual_likelihood)-likelihood)
            passed = error <= 1e-8 and ll_error <= 1e-7
            results.append({'length': length, 'p': p, 'q': q, 'pi0': pi0,
                'max_posterior_error': error, 'loglikelihood_error': ll_error, 'passed': passed})
    report = {'status': 'passed' if all(row['passed'] for row in results) else 'failed',
              'backend': record, 'checks': results, 'selection_basis': 'numerical agreement, never ancestry accuracy'}
    write_json(output / 'audit.json', report)
    if report['status'] != 'passed':
        raise RuntimeError('Double-precision TRACE failed the independent HMM reference audit')
    return report


if __name__ == '__main__':
    audit(sys.argv[1], float(sys.argv[2]))


def budgeted_audit(config, root):
    from .context_study import initialize
    from .study import Budget
    from .trace_numeric import backend_record

    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    if not (root / 'budget.json').exists():
        source = ROOT / 'results/anopheles-local-v3/budget.json'
        if not source.exists():
            source = ROOT / 'reports/full-local-v5/evidence/historical-anopheles-budget.json'
        prior = json.loads(source.read_text())
        if prior.get('running'):
            raise ValueError('Prior budget requires reconciliation')
        write_json(root / 'budget.json', {'running':False, 'elapsed_seconds':prior['elapsed_seconds'], 'limit_seconds':21600})
        write_json(root / 'budget_carryover.json', {'source':str(source), 'record':prior})
    usage = root / 'audit_budget.json'
    spent = json.loads(usage.read_text())['elapsed_seconds'] if usage.exists() else 0
    import time
    with Budget(root,21600) as budget:
        started = time.monotonic()
        try:
            allowance = min(2700-spent,budget.remaining())
            if allowance <= 0:
                raise TimeoutError('Audit allocation exhausted')
            run_command([sys.executable,'-m','ghostbench.context_audit',str(root/'audit'),str(allowance)],
                        root/'audit.stdout.log',timeout=allowance)
        finally:
            write_json(usage,{'elapsed_seconds':spent+time.monotonic()-started,'limit_seconds':2700})
    initialize(config | {'trace_binary_sha256':backend_record()['binary_sha256']}, root)
