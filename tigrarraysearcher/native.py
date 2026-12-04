"""Optional compiled arithmetic; the Python implementations remain available."""
import hashlib
import os
import warnings
from array import array
from importlib import import_module
from importlib.machinery import EXTENSION_SUFFIXES
from multiprocessing import parent_process
from pathlib import Path


_directory = Path(__file__).resolve().parent
# EXTENSION_SUFFIXES only lists files loadable by this interpreter. Keep
# foreign ABI/platform builds as well so an incompatible installation is visible.
_artifacts = sorted(path for path in _directory.glob('_native.*')
                    if path.is_file() and path.suffix.lower() in ('.so', '.pyd'))
_native = None
if os.environ.get('TIGR_AS_DISABLE_NATIVE') == '1':
    _status = 'disabled'
else:
    try:
        extension = import_module('._native', __package__)
        if Path(extension.__file__).name not in {path.name for path in _artifacts}:
            raise ImportError('the imported module is not a packaged extension binary')
        if not all(callable(getattr(extension, name, None))
                   for name in ('solve_dag', 'index_pairs', 'seed_candidates')):
            raise ImportError('the extension does not export all three required kernels')
        _native = extension
        _status = 'loaded'
    except (ImportError, OSError) as error:
        if not _artifacts:
            _status = 'not_found'
            detail = 'no extension binary found'
        elif not any(path.name == '_native' + suffix
                     for path in _artifacts for suffix in EXTENSION_SUFFIXES):
            _status = 'incompatible'
            detail = 'no compatible build among ' + ', '.join(path.name for path in _artifacts)
        else:
            _status = 'load_error'
            detail = str(error)
        if parent_process() is None:
            warnings.warn(
                f'TIGR-AS is using Python kernels ({detail}). '
                'See README.md for native build instructions. Set TIGR_AS_DISABLE_NATIVE=1 '
                'to select the Python backend explicitly.',
                RuntimeWarning, stacklevel=2,
            )


def backend_info():
    """Describe the selected backend and fingerprint even unused binaries."""
    return {
        'backend': 'native' if _native is not None else 'python',
        'status': _status,
        'loaded_file': Path(_native.__file__).name if _native is not None else None,
        'files': {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in _artifacts},
    }


def solve_local(nodes, scores, left, right, connection, period):
    """Pack immutable numbers; C preserves the scalar traversal and tie rules."""
    starts = array('q', (n['start'] for n in nodes))
    ends = array('q', (n['end'] for n in nodes))
    ends_present = set(ends)
    short = array('d', (connection(start-gap,start) if start-gap in ends_present else 0.0
                        for start in starts for gap in range(11)))
    initial = array('d', (score+(connection(left['end'],n['start']) if left else 0.0)
                          for score,n in zip(scores,nodes)))
    suffix = array('d', (connection(n['end'],right['start']) if right else 0.0 for n in nodes))
    empty = connection(left['end'],right['start']) if left and right else 0.0
    return _native.solve_dag(starts,ends,array('d',scores),short,initial,suffix,float(period),empty)


def index_pairs(sequence,hits):
    packed=array('q',(value for h in hits for value in (h[0],h[1],h[4])))
    return _native.index_pairs(sequence.encode('ascii'),packed)


def seed_candidates(sequence,cfg):
    k=cfg.get('_seed_length',4)
    consensus=cfg.get('_box_consensus')
    # Other alphabets/configurations retain the Python oracle. In particular,
    # IUPAC letters are not replaced or silently discarded by this fast path.
    if k not in (3,4) or set(sequence)-set('ACGTN'):
        return None
    if consensus and (len(consensus[0])!=3 or len(consensus[1])!=2 or set(''.join(consensus))-set('ACGT')):
        return None
    names=('spacer_min','spacer_max','internal_max','arm_min','arm_max')
    if any(type(cfg[name]) is not int or not 0<=cfg[name]<=100000 for name in names):
        return None
    return _native.seed_candidates(sequence.encode('ascii'),k,*(cfg[name] for name in names),
        cfg['pair_min'],cfg.get('wobble_seed',False),cfg.get('_wobble_seed_only',False),
        cfg['rescue_box_variants'],consensus[0].encode('ascii') if consensus else None,
        consensus[1].encode('ascii') if consensus else None)


if _native is None:
    solve_local = None
    index_pairs = None
    seed_candidates = None
