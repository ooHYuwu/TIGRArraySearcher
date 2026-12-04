"""Sequence-only review refinement of already selected array annotations.

The original search, trained selectors and cross-architecture resolution run
before this module. No old outputs, reference annotations or manual case IDs
are read at inference. It never adds members or revives competing candidates.
"""
from __future__ import annotations

from . import repeat_competition

VERSION = 'sequence-repeat-competition-v1'


def process_call(sequence, call):
    """Return (retained call or None, sequence comparison audit).

    Boundary proposals are deliberately not applied: conservation gains alone
    did not reliably locate D boxes in the development sequence audit.
    """
    if call.get('architecture') != 'dual':
        return call, dict(method=VERSION, decision='unchanged', reason='dual_only_scope')
    repeat_evidence = repeat_competition.inspect_call(sequence, call)
    if repeat_evidence['reject']:
        return None, dict(method=VERSION, decision='excluded',
                          reason=repeat_evidence['reason'], repeat_comparison=repeat_evidence,
                          labels_used_at_inference=False)
    return call, dict(method=VERSION, decision='unchanged',
                      reason='no_strong_alternative_repeat_structure',
                      repeat_comparison=repeat_evidence,
                      labels_used_at_inference=False)
