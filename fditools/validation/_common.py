"""Shared helpers for the validation tests."""

from __future__ import annotations

import numpy as np

from ..auxiliary.conversions import tfdata, eval_tf


def models_list(SYS):
    """Return ``(names, models)`` from a dict of ``name -> Hm`` (object array)."""
    names = list(SYS.keys())
    models = [np.atleast_2d(np.asarray(SYS[k], dtype=object)) for k in names]
    return names, models


def eval_channel(Hm, o, i, freq):
    """Evaluate channel ``(o, i)`` of a transfer-function array on *freq* (Hz)."""
    return eval_tf(Hm[o, i], freq)


def denom_order(Hm):
    """Denominator order of channel (0,0)."""
    _, den = tfdata(Hm[0, 0])
    return den.size - 1
