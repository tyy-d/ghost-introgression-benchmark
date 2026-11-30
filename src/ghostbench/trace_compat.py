"""Explicit numerical boundary repair for upstream TRACE's EM transition update.

The upstream ratio can round to exactly one, then violate its own strict
probability assertion in the next iteration. Boundaries are projected inward by
1e-6 (larger than float32 epsilon); materially invalid estimates still fail rather than becoming predictions.
The pinned Cython forward/backward code uses float32 local transition and
emission variables, so a 1e-8 inset still rounds back to one. A 1e-6 inset keeps
probabilities inside that arithmetic's representable open interval.
"""

import numpy as np
from tracehmm import TRACE


class BoundedTRACE(TRACE):
    def __init__(self):
        super().__init__()
        self.transition_boundary_repairs = 0

    def update_transitions(self, *args, **kwargs):
        values = np.asarray(super().update_transitions(*args, **kwargs), dtype=float)
        if not np.isfinite(values).all() or (values < -1e-5).any() or (values > 1+1e-5).any():
            raise RuntimeError(f"Invalid TRACE transition estimates: {values}")
        bounded = np.clip(values, 1e-6, 1-1e-6)
        self.transition_boundary_repairs += int(np.count_nonzero(values != bounded))
        return tuple(bounded)
