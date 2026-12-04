"""Learn exact box spacing and construct the initial and expanded DR path pools."""
import numpy as np

from ..nucleotides import DNA_COMPLEMENT
from tigrarraysearcher.DR import dual_interval_discovery as interval
from tigrarraysearcher.DR import dual_interval_paths as paths

FAMILY_SEED_INTERVALS = 4
LOCAL_FAMILY_SEED_INTERVALS = 3


def _learned_family_modes(sequence, *, seed_intervals=FAMILY_SEED_INTERVALS):
    """Learn families from a bounded exact seed without materializing chains.

    A finite maximal fixed-step component has at least k members iff some start
    has k-1 successive starts. Checking that condition is sufficient for family
    learning; exact seed paths are independently built by the unchanged v6 code.
    """
    if isinstance(seed_intervals, bool) or not isinstance(seed_intervals, int) or seed_intervals < 3:
        raise ValueError('At least three consecutive exact intervals are required')
    modes = set()
    alphabet = np.full(256, -1, dtype=np.int32)
    alphabet[list(b'ACGT')] = np.arange(4)
    for strand, seq in (('+', sequence), ('-', sequence.translate(DNA_COMPLEMENT)[::-1])):
        cfg = interval.DEFAULTS
        count = seed_intervals
        bases = alphabet[np.frombuffer(seq.encode('ascii'), dtype=np.uint8)]
        for spacer in range(cfg['spacer_min'], cfg['spacer_max'] + 1):
            width = spacer + 5
            size = len(seq) - width + 1
            if size <= 0:
                continue
            # Encode the five box bases only. Unknown spacer/connector bases
            # remain allowed, exactly as in the scalar exact-seed discovery.
            words = np.zeros(size, dtype=np.int32)
            valid = np.ones(size, dtype=bool)
            for offset in (0, 1, 2, width - 2, width - 1):
                values = bases[offset:offset + size]
                words = (words << 2) | values
                valid &= values >= 0
            words[~valid] = -1
            for gap in range(cfg['connector_min'], cfg['connector_max'] + 1):
                step = width + gap
                starts = size - (count - 1) * step
                if starts <= 0:
                    continue
                first = words[:starts]
                matches = first >= 0
                for i in range(1, count):
                    matches &= first == words[i * step:i * step + starts]
                for code in np.unique(first[matches]):
                    word = ''.join('ACGT'[(int(code) >> shift) & 3]
                                   for shift in (8, 6, 4, 2, 0))
                    modes.add((strand, word[:3], word[3:], spacer, gap))
    return modes


def scan_local_paths(sequence, record_id=None, *, seed_intervals=FAMILY_SEED_INTERVALS):
    """Return only local chain models. record_id is not used by inference.

    Four exact consecutive intervals are required by the initial branch.
    Singleton anchors can then initialize paths in that learned family. The
    explicit count also supports the separate three-interval local pool.
    No historical calls, reference annotations, IDs or coordinates are needed.
    """
    sequence = sequence.upper().replace('U', 'T')
    return _scan_family_modes(sequence, _learned_family_modes(sequence, seed_intervals=seed_intervals))


def _scan_family_modes(sequence, modes):
    carriers = [dict(strand=strand, evidence=dict(C_consensus=c, D_consensus=d,
                    spacer_seed_length=spacer, connector_seed_length=gap))
                for strand, c, d, spacer, gap in sorted(modes)]
    # The frozen routine reads only these family keys from its original prefix.
    # Carriers are never returned as calls, emitted as guides, or validated.
    return paths.supplement_from_existing(sequence, carriers)[len(carriers):]


def scan_local_path_pools(sequence, *, local_seed_intervals=LOCAL_FAMILY_SEED_INTERVALS):
    """Keep four-seed initial hypotheses and add three-seed local alternatives.

    Each family is materialized independently by supplement_from_existing.
    Filtering the complete pool by the original family keys therefore preserves
    the initial branch's objects and stable order, without materializing twice.
    """
    sequence = sequence.upper().replace('U', 'T')
    initial_modes = _learned_family_modes(sequence, seed_intervals=FAMILY_SEED_INTERVALS)
    local_modes = _learned_family_modes(sequence, seed_intervals=local_seed_intervals)
    local_paths = _scan_family_modes(sequence, initial_modes | local_modes)
    def family_key(model):
        evidence = model['evidence']
        return (model['strand'], evidence['C_consensus'], evidence['D_consensus'],
                evidence['spacer_seed_length'], evidence['connector_seed_length'])
    initial_paths = [model for model in local_paths if family_key(model) in initial_modes]
    return initial_paths, local_paths


def role_geometry_key(model):
    """Complete model/unit/role geometry and oriented DNA, preserving multiplicity."""
    units = []
    for unit in model['units']:
        core = unit['guide_core']
        parts = tuple(sorted((name, p['start'], p['end'], p['sequence'])
                             for name, p in unit['segments'].items()))
        units.append((unit['start'], unit['end'], unit['sequence'],
                      core['start'], core['end'], core['sequence'], parts))
    return (model['architecture'], model['strand'], model['start'], model['end'],
            tuple(sorted(units)))
