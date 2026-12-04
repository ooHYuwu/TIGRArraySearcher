"""TIGR-AS: one annotation set, bounded parallel work, verified resume."""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib
import importlib.metadata
import importlib.util
import json
import multiprocessing
import os
import platform
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from . import __version__, runtime


def main(argv=None):
    args, run = _prepare_run(argv)
    started = time.perf_counter()
    try:
        results = _scan_records(args, run)
        metadata, records = _export_results(args.out, results)
        _complete_run(args.out, run, metadata, records, started)
        return 0
    except BaseException as error:
        run.update(status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed", failure_utc=timestamp(),
                   error_type=type(error).__name__, error=str(error), elapsed_seconds=time.perf_counter()-started)
        atomic_json(args.out / "run.json", run)
        if isinstance(error, KeyboardInterrupt):
            return 130
        raise


def _parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--fasta", type=Path, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--architecture", choices=("stem", "dual", "both"), default="both")
    parser.add_argument("--cds", type=Path, help="Optional 1-based closed CDS context; does not crop the input")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--resume", action="store_true", help="Reuse verified record checkpoints with identical inputs/settings/code")
    args = parser.parse_args(argv)
    if args.workers < 1:
        parser.error("--workers must be positive")
    args.fasta = [p.resolve(strict=True) for p in args.fasta]
    if len(set(args.fasta)) != len(args.fasta):
        parser.error("The same FASTA path was supplied more than once")
    for i, path in enumerate(args.fasta):
        if any(path.samefile(old) for old in args.fasta[:i]):
            parser.error("Multiple FASTA paths identify the same file")
    args.out = args.out.resolve()
    if args.out.exists() and not args.out.is_dir():
        parser.error("--out must be a directory")
    if args.out.exists() and any(args.out.iterdir()) and not args.resume:
        parser.error("Output is not empty; choose a new directory or use --resume")
    if args.resume and not (args.out / "run.json").is_file():
        parser.error("--resume requires an existing run.json")
    if args.cds:
        args.cds = args.cds.resolve(strict=True)
    return args, parser


def _dependency_versions(architecture, parser):
    """Check selected engines and record other distributions without importing them."""
    required = {"numpy"}
    if architecture in ("stem", "both"):
        required.update(("ViennaRNA", "pyrodigal"))
    distributions = {"numpy": "numpy", "scipy": "scipy", "biopython": "Bio",
                     "ViennaRNA": "RNA", "pyrodigal": "pyrodigal"}
    versions, errors = {}, []
    for distribution, module_name in distributions.items():
        module = None
        if distribution in required:
            try:
                module = importlib.import_module(module_name)
            except Exception as error:
                # An installed distribution can still have a broken binary dependency.
                errors.append(f"{distribution} (import {module_name}: {error})")
                continue
        try:
            versions[distribution] = importlib.metadata.version(distribution)
        except importlib.metadata.PackageNotFoundError:
            if module is not None:
                version = getattr(module, "__version__", None)
                if not version:
                    errors.append(f"{distribution} (cannot identify version)")
                else:
                    versions[distribution] = "module:" + str(version)
            elif importlib.util.find_spec(module_name) is None:
                versions[distribution] = "not installed"
            else:
                versions[distribution] = "present (version unknown)"
    if errors:
        parser.error(f"--architecture {architecture} requires working dependencies: "
                     + "; ".join(errors) + ". Install them with: python -m pip install -r requirements.txt")
    return versions, sorted(required)


def _prepare_run(argv):
    args, parser = _parse_args(argv)
    # Set limits before preflight loads NumPy and before spawning any workers.
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    dependencies, required = _dependency_versions(args.architecture, parser)
    from .native import backend_info

    runtime_files = sorted(p for p in runtime.HERE.rglob("*")
                           if p.is_file() and p.suffix in (".py", ".json", ".c") and "__pycache__" not in p.parts)
    inputs = [*args.fasta, *([args.cds] if args.cds else [])]
    identity = dict(version=__version__, architecture=args.architecture,
                    source_hashes={p.relative_to(runtime.HERE).as_posix(): sha(p) for p in runtime_files},
                    native_backend=backend_info(),
                    required_dependencies=required, dependencies={name: dependencies[name] for name in required},
                    input_hashes={str(p): sha(p) for p in inputs}, cds=str(args.cds) if args.cds else None)
    fingerprint = _digest(identity)
    if args.resume:
        previous = json.loads((args.out / "run.json").read_text(encoding="utf-8"))
        if previous.get("fingerprint") != fingerprint:
            parser.error("Resume rejected: input, model, code, dependencies, native backend, "
                         "or annotation settings changed. Use a new output directory.")
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / ".checkpoints").mkdir(exist_ok=True)
    run = dict(status="running", started_utc=timestamp(), fingerprint=fingerprint, **identity,
               workers=args.workers, python=sys.version, platform=platform.platform(),
               output_scope="one_selected_flat_annotation_set", reference_annotations_consumed=False,
               probability_calibrated=False, completed_records=0, resumed_records=0)
    # Report the full inventory, while only dependencies used by this run affect resume.
    run["dependencies"] = dependencies
    atomic_json(args.out / "run.json", run)
    return args, run


def _iter_tasks(fasta_paths, cds):
    from . import io

    annotations = io.read_cds(cds) if cds else []
    content_ids = set()
    for path in fasta_paths:
        for record_id, sequence in io.read_fasta(path):
            task = dict(source_file=str(path), fasta_id=record_id, sequence=sequence,
                        sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                        cds=io.match_cds(annotations, path, record_id, len(sequence)))
            content_id = (record_id, task["sequence_sha256"])
            if content_id in content_ids:
                raise ValueError("Duplicate FASTA ID and DNA across input files: " + record_id)
            content_ids.add(content_id)
            yield checkpoint_key(task), task


def _read_checkpoint(path, fingerprint, task):
    envelope = json.loads(path.read_text(encoding="utf-8"))
    body = dict(fingerprint=envelope["fingerprint"], result=envelope["result"])
    if body["fingerprint"] != fingerprint or envelope.get("body_sha256") != _digest(body):
        raise ValueError("Checkpoint failed integrity validation: " + str(path))
    result = body["result"]
    if any(result["status"].get(k) != task[k] for k in ("source_file", "fasta_id", "sequence_sha256")):
        raise ValueError("Checkpoint record identity differs from current input: " + str(path))
    if any(tuple(c["record_key"]) != (task["source_file"], task["fasta_id"]) for c in result["selected"]):
        raise ValueError("Checkpoint selected call identity differs from current input: " + str(path))
    return result


def _keep_result(out, run, results, key, result, resumed=False):
    if not resumed:
        # Normalize numeric mapping keys so fresh and resumed exports agree.
        result = json.loads(json.dumps(result, ensure_ascii=False, allow_nan=False))
        body = dict(fingerprint=run["fingerprint"], result=result)
        atomic_json(out / ".checkpoints" / (key + ".json"), dict(**body, body_sha256=_digest(body)))
    results[key] = result
    run["completed_records"] = len(results)
    run["resumed_records"] += int(resumed)
    atomic_json(out / "run.json", run)
    status = result["status"]
    print(json.dumps(dict(fasta_id=status["fasta_id"], arrays=status["array_count"], units=status["unit_count"],
                          completed=len(results), resumed=resumed), ensure_ascii=False), flush=True)


def _scan_records(args, run):
    os.environ["PYTHONHASHSEED"] = "0"
    results = {}
    iterator = iter(_iter_tasks(args.fasta, args.cds))
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("spawn"),
                             initializer=runtime.initialize, initargs=(args.architecture, run["native_backend"])) as pool:
        pending = {}
        exhausted = False
        while pending or not exhausted:
            while not exhausted and len(pending) < 2 * args.workers:
                try:
                    key, task = next(iterator)
                except StopIteration:
                    exhausted = True
                    break
                cached = args.out / ".checkpoints" / (key + ".json")
                if args.resume and cached.exists():
                    result = _read_checkpoint(cached, run["fingerprint"], task)
                    _keep_result(args.out, run, results, key, result, resumed=True)
                else:
                    pending[pool.submit(runtime.scan_task, task)] = key
            if pending:
                completed, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in completed:
                    _keep_result(args.out, run, results, pending.pop(future), future.result())
    return results


def _export_results(out, results):
    from . import annotations as exporter

    selected, audit, branch_audit, statuses = [], [], [], []
    for result in sorted(results.values(), key=lambda r: (r["status"]["source_file"], r["status"]["fasta_id"])):
        statuses.append(result["status"])
        for item in result["selected"]:
            item = dict(item, record_key=tuple(item["record_key"]), priority=tuple(item["priority"]))
            selected.append(exporter.Candidate(**item))
        audit.extend(result["audit"])
        branch_audit.extend(dict(source_file=result["status"]["source_file"], fasta_id=result["status"]["fasta_id"], **item)
                            for item in result["branch_audit"])
    with TemporaryDirectory(prefix=".export-", dir=out) as temporary:
        stage = Path(temporary)
        metadata = exporter.export_annotations(stage, selected, audit, priority_description="Frozen branch selection and recorded physical-core resolution")
        with (stage / "records.tsv").open("w", encoding="utf-8", newline="") as handle:
            fields = list(statuses[0]) if statuses else ["source_file", "fasta_id", "length_nt", "array_count", "unit_count"]
            writer = csv.DictWriter(handle, fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(statuses)
        with (stage / "audit/branch_selection.jsonl").open("w", encoding="utf-8") as handle:
            for item in branch_audit:
                handle.write(json.dumps(item, ensure_ascii=False) + "\n")
        for path in sorted(stage.rglob("*")):
            if path.is_file() and path.name != "run.json":
                target = out / path.relative_to(stage)
                target.parent.mkdir(parents=True, exist_ok=True)
                os.replace(path, target)
    return metadata, len(statuses)


def _complete_run(out, run, metadata, records, started):
    selection = json.loads((runtime.HERE / "runtime_selection.json").read_text(encoding="utf-8"))
    run.update(**metadata, status="completed", completed_utc=timestamp(), elapsed_seconds=time.perf_counter()-started,
               records=records, selection=selection,
               output_hashes={p.relative_to(out).as_posix(): sha(p)
                              for p in sorted([*out.glob("*"), *out.glob("audit/*.jsonl")])
                              if p.is_file() and p.name != "run.json"})
    atomic_json(out / "run.json", run)
    print(json.dumps(dict(status="completed", arrays=metadata["arrays"], units=metadata["units"], records=records, output=str(out)),
                     ensure_ascii=False), flush=True)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical(value):
    # JSON turns numeric mapping keys into strings. Normalize before sorting.
    normalized = json.loads(json.dumps(value, ensure_ascii=False, allow_nan=False))
    return json.dumps(normalized, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def atomic_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def checkpoint_key(task):
    return _digest([task["source_file"], task["fasta_id"], task["sequence_sha256"]])


if __name__ == "__main__":
    raise SystemExit(main())
