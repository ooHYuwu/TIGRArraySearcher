"""Selected unit geometry and operations on 0-based half-open intervals."""


def evidence_units(call):
    """Return units and their source, preferring guide units over old periods.

    Discovery coordinates remain in the call for provenance. They must not
    silently replace the selected guide phase in core-overlap calculations.
    """
    model = call.get('validation', {}).get('box_model', {})
    for key in ('guide_units', 'units'):
        if model.get(key):
            return model[key], 'validation.box_model.' + key
    return call['units'], 'discovery.units'


def physical_unit_blocks(call, gap=800):
    """Describe physical blocks without deleting distant family members.

    The same configured gap is used for every Stem discovery source. A family
    may contain several blocks; its accumulated information must not erase a
    competing interpretation of one local block before family consolidation.
    """
    units, _ = evidence_units(call)
    blocks = []
    for unit in sorted(units, key=lambda u: (u['start'], u['end'])):
        if not blocks or unit['start']-blocks[-1]['end'] > gap:
            blocks.append(dict(start=unit['start'], end=unit['end'], unit_count=1))
        else:
            blocks[-1]['end'] = max(blocks[-1]['end'], unit['end'])
            blocks[-1]['unit_count'] += 1
    return blocks


def merge_intervals(intervals):
    """Return the sorted union, merging touching intervals and omitting empty ones."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        elif end > start:
            merged.append((start, end))
    return merged


def intersection_length(first, second):
    """Count bases shared by two sorted lists of disjoint intervals."""
    total, i, j = 0, 0, 0
    while i < len(first) and j < len(second):
        a, b = first[i]
        c, d = second[j]
        total += max(0, min(b, d) - max(a, c))
        if b <= d:
            i += 1
        else:
            j += 1
    return total
