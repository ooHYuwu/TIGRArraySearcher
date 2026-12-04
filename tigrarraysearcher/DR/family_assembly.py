"""Choose the exact seed and assemble selected guide roles into a DR family."""
from ..nucleotides import DNA_COMPLEMENT

from tigrarraysearcher.DR import dual_interval_paths as interval_paths
from .dual_interval_discovery import DEFAULTS
from .guide_assembly import _materialize


def _role_key(node):
    return tuple((role, node['unit']['segments'][role]['start'],
                  node['unit']['segments'][role]['end'])
                 for role in ('C1', 'D1', 'C2', 'D2'))


def _seed_key(a, b):
    return (('C1', a['C']['start'], a['C']['end']),
            ('D1', a['D']['start'], a['D']['end']),
            ('C2', b['C']['start'], b['C']['end']),
            ('D2', b['D']['start'], b['D']['end']))


def _best_seed(sequence, family, modes):
    strand, c, d = family
    seq = sequence if strand == '+' else sequence.translate(DNA_COMPLEMENT)[::-1]
    seeds = []
    for spacer, gap in sorted(modes):
        for seed in interval_paths._exact_chains(seq,c,d,spacer,gap):
            if len(seed) >= 4:
                seeds.append((seed,spacer,gap))
    if not seeds:
        return None
    # A coordinate-free sequence tie-break precedes relative seed position.
    return min(seeds,key=lambda item:(-len(item[0]),
        seq[item[0][0]['start']:item[0][-1]['end']],item[1],item[2],item[0][0]['start']))


def _path_model(sequence,selected,family,phase,seed,source_count):
    # Shared guide flanks are legal even when the original whole intervals
    # overlap. The actual C1..D2 cores must be non-overlapping; re-partitioning
    # then assigns each inter-guide nucleotide exactly once or to a gap.
    materialized_nodes=[dict(n,normal_connector=DEFAULTS['connector_max']) for n in selected]
    model=_materialize(sequence,materialized_nodes)
    normal_edges=[]; interrupt_edges=[]; blocks=[];current=[]
    for i,node in enumerate(selected):
        if i:
            previous=selected[i-1]
            gap=node['start']-previous['end']
            edge=dict(left_core=[previous['start'],previous['end']],right_core=[node['start'],node['end']],
                      observed_gap_nt=gap,guide_roles_compatible=True)
            # This categorizes, never removes, a selected transition. It is
            # not used for matching or forcing a reference to be complete.
            if 0 <= gap <= DEFAULTS['connector_max']:
                edge['kind']='ordinary_inter_guide_connection'
                normal_edges.append(edge)
            else:
                edge['kind']='observed_interruption'
                interrupt_edges.append(edge)
                blocks.append(current);current=[]
        current.append(node)
    if current:blocks.append(current)
    model['model_kind']='joint_compatible_family_assembly'
    # The reused materializer carries the earlier rejected prototype's
    # opening-cost metadata; it is not part of this objective.
    model['evidence'].pop('array_open_cost',None)
    model['evidence'].update(
        assembly_selection='one exact compatible-guide DP per learned anchor phase; at most two per strand/C/D family',
        anchor_phase=phase, anchor_seed_interval_count=len(seed),
        anchor_seed_intervals_oriented0=[[x['start'],x['end']] for x in seed],
        source_local_path_count=source_count,
        joint_selection_score=sum(n['score'] for n in selected),
        score_definition='sum over 10 box bases per guide: +1 exact ACGT, -1 mismatch including IUPAC; forced learned exact-seed phase',
        score_is_calibrated=False, local_block_count=len(blocks),
        local_blocks=[dict(start=min(n['start'] for n in b),end=max(n['end'] for n in b),guide_count=len(b)) for b in blocks],
        ordinary_connections=normal_edges, interruption_connections=interrupt_edges,
        maximum_interruption_nt=max([e['observed_gap_nt'] for e in interrupt_edges]+[0]),
        biological_array_count='unresolved; a multi-block input-wide hypothesis is not a known transcript',
        family_or_orientation_selection='competing family hypotheses; no global winner asserted')
    model['interpretation']='Jointly selected non-overlapping complete guides in one input-learned family; multiple local blocks and orientation/phase remain explicit.'
    return model
