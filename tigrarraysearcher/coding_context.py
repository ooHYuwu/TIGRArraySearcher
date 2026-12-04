"""Predicted protein-coding context, separate from TIGR/Tas classification."""
import pyrodigal
from tigrarraysearcher.unit_geometry import evidence_units, intersection_length, merge_intervals


def annotate_coding_context(calls, sequence):
    """Predict one record once and annotate union CDS/core overlap in-place.

    Coordinates are sequence-relative, 0-based half-open on either strand.
    Prefer validated box-model units to discovery units. Overlap is not evidence
    of Tas identity and does not prove that overlapping functional RNA is absent.
    No candidate support/confidence fields are changed here.
    """
    if not calls:
        return
    finder = pyrodigal.GeneFinder(meta=True)
    sequence = sequence.upper().replace("U", "T")
    metadata = {"method": "Pyrodigal GeneFinder(meta=True)", "version": pyrodigal.__version__,
                "coordinate_system": "0-based half-open", "sequence_length": len(sequence),
                "interpretation": "predicted coding potential;not Tas classification or RNA exclusion"}
    status, error, predicted = "ok", None, None
    if len(sequence) < finder.min_edge_gene:
        status = "not_evaluated_short_sequence"
        metadata["minimum_edge_gene_length"] = finder.min_edge_gene
    else:
        try:
            predicted = finder.find_genes(sequence)
        except (RuntimeError, ValueError) as exc:
            status, error = "prediction_failed", f"{type(exc).__name__}: {exc}"
    genes = ([] if predicted is None else
             [{"prediction_index": i, "start": gene.begin - 1, "end": gene.end,
               "strand": "+" if gene.strand == 1 else "-"}
              for i, gene in enumerate(predicted, 1)])
    coding_union = merge_intervals((g["start"], g["end"]) for g in genes)
    for call in calls:
        units, core_source = evidence_units(call)
        cores = merge_intervals((unit["start"], unit["end"]) for unit in units)
        core_nt = sum(end - start for start, end in cores)
        context = dict(metadata, status=status, core_source=core_source,
                       core_nt=core_nt, predicted_gene_count=None if predicted is None else len(genes),
                       overlapping_genes=[], overlap_nt=None, overlap_fraction=None)
        if error is not None:
            context["error"] = error
        if predicted is not None:
            overlap = intersection_length(cores, coding_union)
            context["overlap_nt"] = overlap
            context["overlap_fraction"] = overlap / core_nt if core_nt else None
            context["overlapping_genes"] = [dict(g, core_overlap_nt=n) for g in genes
                                             if (n := intersection_length(cores, [(g["start"], g["end"])])) > 0]
            if not core_nt:
                context["status"] = "no_unit_core"
        call["coding_context"] = context
