# TIGR-AS

TIGR-AS 0.6.1 finds dual-repeat (DR) and stem-loop (SL) TIGR arrays on both strands of DNA windows around Tas genes. It reports array membership, strand and the boundaries of the two spacers in each unit.

## Installation and first run

Extract the release, open its top-level directory and run these commands in a Python 3.12 environment. The ten included windows work offline once the dependencies are installed.

```sh
python -m pip install -r requirements.txt
python -m tigrarraysearcher --fasta test/test.fa --out calls
```

The default runs both architectures. For DR alone, install NumPy and select `dual`.

```sh
python -m pip install -c requirements.txt numpy
python -m tigrarraysearcher --fasta test/test.fa --architecture dual --out calls_dr
```

Pass plain or gzip-compressed FASTA. To supply central CDS coordinates, add `--cds central.tsv`. Choose a new output directory for a new run. Use `python -m tigrarraysearcher --help` for all options.

## Newly annotated arrays

The [gzip-compressed GenBank windows](example/new_arrays.gb.gz) and [array FASTA](example/new_arrays.fa) contain the predictions from the previously unannotated TIGRSafari application set. The 4,366 windows with calls contain 6,333 predicted arrays. Individual arrays are classified as DR (2,016), SL (4,160) or mixed (157).

Each GenBank record contains the original DNA orientation and one `CENTRAL` feature. The window includes the central CDS and up to 1,000 bp of available sequence on each side. It extends farther on either side when needed to include every predicted array on that record. The LOCUS name ends in `|offset`, the number of bases removed from the original window's left end. Adding this offset to a local position gives its position on the original TIGRSafari record.

Each FASTA record contains one complete predicted array, including gaps between its units. Its sequence follows the predicted strand. Use `identifier_map.tsv` in `Reproduction.zip` to match FASTA IDs to the short array IDs in the study workbooks. In the header, `locus` matches the GenBank LOCUS, `start_1based` and `end_1based` are inclusive coordinates on that cropped record, and `source_start_1based` and `source_end_1based` are inclusive coordinates on the original window. Coordinates ascend on both strands. To recover a minus-strand sequence, reverse-complement the indicated interval.

To convert the example GenBank records into scanner inputs, run:

```sh
python tools/prepare_tigrsafari_input.py example/new_arrays.gb.gz example_inputs
python -m tigrarraysearcher --fasta example_inputs/windows.fna --cds example_inputs/central.tsv --out example_calls
```

The published predictions were made on the full source windows. The cropped records provide the sequence context for inspecting those calls. The [Figshare study data](https://doi.org/10.6084/m9.figshare.35309962) document the study partitions and original prediction coordinates. Download the four files together. Extract `Evidence.zip` so that the `Evidence/` folder sits beside `Supplementary Data.xlsx`. Extract `Reproduction.zip` into a sibling folder named `Reproduction/`.

## Source layout


| Directory                                                   | Contents                                                                                     |
| ----------------------------------------------------------- | -------------------------------------------------------------------------------------------- |
| [example](example/)                                         | GenBank windows and their predicted array sequences                                          |
| [test](test/)                                               | Ten-window FASTA, expected per-window counts, regression tests and input regeneration script |
| [training](training/README.md)                              | Numerical fitting code and instructions for reproducing the M1–M4 fits and held-out scores  |
| [tigrarraysearcher](tigrarraysearcher/)                     | Command-line entry point, shared sequence handling, conflict resolution and output           |
| [DR](tigrarraysearcher/DR/) and [SL](tigrarraysearcher/SL/) | Architecture-specific detection and assembly                                                 |
| [M1](tigrarraysearcher/model/M1/)                           | SL array scoring and selection                                                               |
| [M2](tigrarraysearcher/model/M2/)                           | Initial DR array scoring and selection                                                       |
| [M3](tigrarraysearcher/model/M3/)                           | DR unit-level scoring                                                                        |
| [M4](tigrarraysearcher/model/M4/)                           | Selection of local DR alternatives                                                           |
| [tools](tools/)                                             | TIGRSafari input conversion, optional native build, WebLogo reports and Excel export         |

To follow a prediction in the source, start with [runtime.py](tigrarraysearcher/runtime.py). The SL branch builds candidates in [SL/engine.py](tigrarraysearcher/SL/engine.py) and passes them to M1. The DR branch assembles candidates in [DR/terminal_completion.py](tigrarraysearcher/DR/terminal_completion.py), applies M2 and M3, then evaluates local alternatives with M4. The two branches meet in [resolver.py](tigrarraysearcher/resolver.py). [annotations.py](tigrarraysearcher/annotations.py) writes the selected arrays and their coordinates.

Each model directory contains its implementation and frozen `parameters.json`. These parameters travel with the software, so predictions run offline. To refit a model or reproduce the paper's held-out scores, download the [TIGR-AS training data](https://huggingface.co/datasets/ooHYuwu/tigr-as_training), keep the `TIGR-AS_training_data_0.6.1/` directory intact, and follow the [training instructions](training/README.md).

Run the offline tests from the repository root:

```sh
python -m unittest discover -s test -v
```

The ten-window regression expects 6 DR and 7 SL arrays, comprising 217 units. [Expected counts by window](test/expected.tsv). To regenerate the fixture from the original TIGRSafari download, run `python test/prepare_test_input.py tigrfulldatabase.gb`.

## Output

See [OUTPUT_SCHEMA.md](OUTPUT_SCHEMA.md) for the field dictionary, table joins, strand and coordinate conventions, and a worked negative-strand example.


| Files                                    | Contents                                                                      |
| ---------------------------------------- | ----------------------------------------------------------------------------- |
| `arrays.tsv`, `units.tsv`                | Array and unit coordinates, 1-based inclusive                                 |
| `parts.tsv`, `arrays.jsonl`              | Role coordinates and structured annotations, 0-based with an exclusive end    |
| `records.tsv`, `arrays.fna`, `units.fna` | Per-record counts, including zero calls, and annotated sequences              |
| `run.json`, `audit/`                     | Run settings, dependency versions, backend provenance and candidate decisions |

Export BED/GFF3 tracks with `python -m tigrarraysearcher.export_tracks --arrays calls/arrays.jsonl --out tracks`. For SL pairing and coding-overlap evidence, run `python -m tigrarraysearcher.SL.postprocess_evidence --fasta test/test.fa --arrays calls/arrays.jsonl --out sl_evidence.tsv`.

## Sequence reports and Excel workbook

After a scan, pass its output directory to any reporting tool. `review_report.py` uses the Python standard library alone. Install only the dependencies for the other reports you use.

```sh
python tools/review_report.py --input calls --out review_report
python -m pip install weblogo==3.9.0 openpyxl==3.1.5
python tools/weblogo_report.py --input calls --out logo_report
python tools/export_excel.py --input calls --out results.xlsx
```

Open `review_report/index.html` in a browser to inspect arrays one by one. Each card displays the member units in strand orientation with role-colored segments aligned above a vector sequence logo, and lets you filter calls or export review notes as TSV. Add `--cds central.tsv` to include central CDS context. [Interactive review script](tools/review_report.py)

Choose a new or empty logo directory and open `logo_report/index.html` in a browser. Each plot summarizes the units from one predicted array in strand orientation. Mixed arrays have separate DR and SL plots. Units are aligned by their annotated parts so a length difference in one spacer does not shift the next box. Each position shows how many units contributed an A, C, G or T. The report includes browser-readable SVG and native WebLogo EPS graphics. [WebLogo report script](tools/weblogo_report.py)

The workbook contains filterable `arrays`, `units`, `parts` and `records` sheets. Match `array_id` across arrays and units, and `unit_id` across units and parts. Array and unit coordinates are 1-based and inclusive. Part coordinates are 0-based with an exclusive end. IDs stay as text, coordinates and counts are numeric, and records with zero calls are included. [Excel export script](tools/export_excel.py)

## Optional C extension

The bundled binary targets CPython 3.12 on x86-64 GNU/Linux. An incompatible interpreter, including CPython 3.13, reports a warning and uses the Python kernels. To compile for your interpreter, install its development headers, GCC on Linux or MSVC on Windows, and run:

```sh
python -m pip install setuptools
python tools/build_native.py
```

Set `TIGR_AS_DISABLE_NATIVE=1` before launching Python to select the Python kernels explicitly. The two backends produced identical annotation results on the ten regression windows. Floating-point scores can vary across builds. The generated `run.json` records the selected backend, its load status and the identity of available binaries. Resuming requires a matching run fingerprint.

## License and sources

TIGR-AS code and frozen model parameters use the [MIT License](LICENSE). The same file includes the copyright notice for portions adapted from TIGRFinder, copyright 2026 Lawrence Y Long.

- `DR/dual_interval_paths.py` and `DR/dual_interval_unknown_paths.py` adapt the position-first extension rules for C/D boxes and their spacing. [Upstream DR implementation](https://github.com/oohs/TIGRFinder/blob/2f0c3a7437d40a2947c4bc28381bee0f13afcc4f/tigrfinder/dual_repeat.py)
- `SL/stem_joint_assembly.py` adapts the order in which box substitutions and spacer-length variants enter SL extension. [Upstream SL implementation](https://github.com/oohs/TIGRFinder/blob/2f0c3a7437d40a2947c4bc28381bee0f13afcc4f/tigrfinder/stem_loop.py)

The example and test DNA come from TIGRSafari. The project MIT license covers the TIGR-AS code and models. Source records retain their original terms. [TIGRSafari](https://tigr.bio/) · [Xu et al.](https://doi.org/10.64898/2026.09.09.750476)
