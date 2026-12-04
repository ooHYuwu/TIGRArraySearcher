"""DNA complement tables and Shannon entropy for sequence and column profiles."""
from collections import Counter
from math import log2

_BASES = "ACGTRYSWKMBDHVN"
_COMPLEMENTS = "TGCAYRSWMKVHDBN"

# Frozen model inputs and output records use their original alphabet contracts.
UPPERCASE_DNA_COMPLEMENT = str.maketrans(_BASES, _COMPLEMENTS)
IUPAC_DNA_COMPLEMENT = str.maketrans(_BASES + _BASES.lower(), _COMPLEMENTS + _COMPLEMENTS.lower())
DNA_COMPLEMENT = {**IUPAC_DNA_COMPLEMENT, ord("U"): ord("A"), ord("u"): ord("a")}


def shannon_entropy(values):
    """Base-2 Shannon entropy of the observed symbols, in encounter order."""
    counts = Counter(values)
    total = sum(counts.values())
    return -sum(n / total * log2(n / total) for n in counts.values()) if total else 0.0
