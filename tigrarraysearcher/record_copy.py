"""Copy internal annotation records using the C pickle implementation.

Only process-created records are serialized, never external pickle inputs.
These records contain builtin containers, scalar annotations and tuples.
Pickle memoization retains repeated references and cycles within each copy;
independent calls create independently mutable records.
"""
import pickle
from copy import deepcopy as _deepcopy

_ATOMIC = (str, int, float, bool, bytes, type(None))


def clone_record(value):
    if type(value) in _ATOMIC:
        return value
    if type(value) in (dict, list, tuple):
        return pickle.loads(pickle.dumps(value, protocol=5))
    return _deepcopy(value)
