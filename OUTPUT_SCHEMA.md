# TIGR-AS 0.6.1 output schema

After a scan, check that `status` in `run.json` is `completed`. Start with `arrays.tsv` to locate predictions, `units.tsv` to inspect their members, and `parts.tsv` to extract individual boxes or spacers. To count all input records, including those with no predictions, use `records.tsv`.

## Files in the scan output directory


| File                           | One row or record per                                       | Contents                                                                      |
| ------------------------------ | ----------------------------------------------------------- | ----------------------------------------------------------------------------- |
| `records.tsv`                  | Input FASTA record                                          | Input length, branch counts and final array and unit counts                   |
| `arrays.tsv`                   | Final array                                                 | Input record, architecture, strand, array span and number of units            |
| `units.tsv`                    | Member unit                                                 | Parent array, unit and core coordinates, oriented sequence and named segments |
| `parts.tsv`                    | Named segment of a unit                                     | Role, coordinates and oriented segment sequence                               |
| `arrays.jsonl`                 | Final array                                                 | Array, nested units and segments, sequences and available selection evidence  |
| `arrays.fna`, `units.fna`      | Final array or member unit, respectively                    | DNA sequences in the selected strand orientation                              |
| `audit/selection.jsonl`        | Resolver decision or event                                  | How competing candidates were retained, merged or excluded                    |
| `audit/branch_selection.jsonl` | Enabled branch or final refinement step for an input record | Candidate counts, branch decisions and final refinement                       |
| `run.json`                     | Run                                                         | Status, settings, input and software identity, backend and totals             |

TSV files are UTF-8 with a header row. A JSONL file has one JSON object per nonblank line. If a completed scan finds no arrays, `arrays.tsv`, `units.tsv` and `parts.tsv` contain their headers, the annotation JSONL and both FASTA files are empty, and the input records still appear in `records.tsv`.

## Coordinates, strand and joins

All genomic positions refer to the **input FASTA record as supplied**. This also applies to negative-strand calls and to windows extracted from a longer contig. A central CDS supplied with `--cds` provides context. It does not reset the coordinate origin.


| Representation                                                                      | Start and end           | Length            |
| ----------------------------------------------------------------------------------- | ----------------------- | ----------------- |
| `arrays.tsv`, `units.tsv`, FASTA header coordinates, GFF3 and optional score tables | 1-based, both inclusive | `end - start + 1` |
| `parts.tsv`, JSON array/unit/segment `start` and `end`, nested `segments_json`, BED | 0-based, end exclusive  | `end - start`     |

For a nonempty 0-based interval `[s, e)`, the corresponding 1-based interval is `s + 1` through `e` on **either strand**. A zero-length segment has `s == e` and an empty sequence. Array spans include the DNA between successive units and may include terminal sequence. Use unit or part intervals for member coverage.

The [bundled GenBank windows](example/new_arrays.gb.gz) are gzip-compressed. `tools/prepare_tigrsafari_input.py` reads both plain and gzip-compressed GenBank files. Each cropped window has a LOCUS name ending in `|offset`. Add that offset to a position on the cropped record to obtain the position on the original TIGRSafari window, keeping the same coordinate convention. For instance, local 1-based position 292 on a record ending in `|9000` corresponds to position 9292 on its source window.

**Worked negative-strand example.** In the [ten-window test](test/test.fa), array `TIGR_14e7ddca1ab19097` spans `[9552, 20999)` in JSON and `9553..20999` in `arrays.tsv`. Its first unit has a `C1` segment at `[20990, 20993)`. The input FASTA slice at these coordinates is `AAA`; the segment sequence in the output is `TTT`. Use the segment string directly for a strand-oriented logo. Reverse-complement only when extracting the interval yourself from the input DNA.


| Join                                        | Key                                                                                              |
| ------------------------------------------- | ------------------------------------------------------------------------------------------------ |
| Input record → arrays                      | `(source_file, fasta_id)`. A FASTA ID can recur in different input files with different DNA.     |
| Array → units, JSONL object or array FASTA | `array_id`, an opaque `TIGR_…` identifier derived from the input identity and selected geometry |
| Unit → parts or unit FASTA                 | `unit_id`, e.g. `TIGR_14e7ddca1ab19097\|unit=001`                                                 |

`unit_index` starts at 1 and follows the order of `units[]` in that array's JSON object. The order can differ by architecture and strand. Sort explicitly by genomic start for a genome browser, or by distance along the selected strand for a strand-oriented display. Within a unit, `parts.tsv` rows are sorted by input coordinates.

As a check on a completed run, the sum of `records.tsv.array_count` equals the number of data rows in `arrays.tsv`. The sum of `arrays.tsv.unit_count` equals the number of data rows in `units.tsv`. Count a mixed array once.

## TSV field dictionary

Field names shared by tables have the same meaning. Use the column suffix to identify the coordinate convention.


| Field                                          | Meaning                                                                                                                                                                                                           |
| ---------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `source_file`, `fasta_id`                      | Resolved input FASTA path and the first whitespace-delimited token of the FASTA header                                                                                                                            |
| `array_id`, `unit_id`, `unit_index`            | Array identifier, member identifier and 1-based index within the parent array                                                                                                                                     |
| `architecture`                                 | Array-level label:`dual` (dual-repeat, DR), `stem` (stem-loop, SL) or `mixed`. In `units.tsv` this column repeats the **parent** label.                                                                           |
| `strand`                                       | `+` or `-`, the orientation selected by the sequence model                                                                                                                                                        |
| `start_1based`, `end_1based`                   | Inclusive bounds of the array or unit described by the row                                                                                                                                                        |
| `core_start_1based`, `core_end_1based`         | Inclusive bounds of the unit core used to compare overlapping candidates. The full unit may extend beyond this interval.                                                                                          |
| `core_geometry_source`                         | `guide_core` uses the explicit core. `four_box_extent` uses the outermost coordinates of C1, D1, C2 and D2. `emitted_unit_span_without_role_assignment` uses the full emitted unit as a fallback.                 |
| `segments_json`                                | A JSON object inside one`units.tsv` cell, keyed by role. Each segment has 0-based `start`, exclusive `end` and strand-oriented `sequence`. Read the TSV with a tab-delimited CSV reader before decoding the JSON. |
| `role`, `start_0based`, `end_0based_exclusive` | Name and half-open interval of the segment in a`parts.tsv` row                                                                                                                                                    |
| `sequence`                                     | DNA in the predicted orientation for the entire member in`units.tsv`, or its individual segment in `parts.tsv`                                                                                                    |
| `unit_count`                                   | In`arrays.tsv`, the number of emitted units in this array. In `records.tsv`, the total across all final arrays on that input record.                                                                              |

**Named parts in 5′→3′ model order**


| Unit geometry | Roles                                                                                  |
| ------------- | -------------------------------------------------------------------------------------- |
| DR            | `left_edge`, `C1`, `spacer1`, `D1`, `connection2`, `C2`, `spacer2`, `D2`, `right_edge` |
| SL            | `left_arm`, `C1`, `spacer1`, `D1`, `internal`, `C2`, `spacer2`, `D2`, `right_arm`      |

`spacer1` and `spacer2` are spacer A and spacer B. Each lies between its corresponding C and D boxes. `connection2` (DR) and `internal` (SL) connect D1 to C2. The outer regions are the assigned DR edges or the two SL arms. A per-unit role is distinct from a gap **between** units. In a mixed array, compatible DR and SL candidates have been combined. Use each JSON unit's `geometry_architecture` to select its role order.

**Additional fields in `records.tsv`**


| Field                                | Meaning                                                                                                                                                                      |
| ------------------------------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sequence_sha256`, `length_nt`       | Digest and length in nucleotides of the normalized input DNA, with whitespace removed, bases uppercased and U converted to T                                                 |
| `cds_count`                          | Number of supplied CDS annotation rows associated with this input record                                                                                                     |
| `array_count`                        | Final number of arrays after resolving competition and refining predictions                                                                                                  |
| `stem_candidates`, `dual_candidates` | SL candidates supplied to M1, and DR candidates considered at local selection (M4, with the initial candidate count as fallback). These counters refer to different stages.  |
| `stem_selected`, `dual_selected`     | Calls admitted by their respective branches before cross-branch resolution and final refinement. Disabled branches have zero counts. Their sum can differ from`array_count`. |
| `elapsed_seconds`                    | Worker processing time for this record. Resumed records retain their saved timing.                                                                                           |

## Nested JSON and FASTA

`arrays.jsonl` is the most complete source for one annotation. The top level includes `array_id`, `source_file`, `fasta_id`, `architecture`, `strand`, `start`, `end` and `units`. `coordinate_system` records the interval convention, `strand_basis` identifies the selected sequence model, and `interpretation` describes the call. `input_sequence_sha256` refers to the whole normalized input record. `sequence_forward` contains only the array span in input orientation.

Each item in `units[]` has `start`, `end`, `sequence`, `segments` and `core_geometry_source`. The ordinal position maps it to `unit_index` in the TSV. Further fields depend on the route that produced the call:


| Field or group                                                        | Meaning when present                                                                                                                         |
| --------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------- |
| `guide_core`                                                          | Explicit core interval for a unit                                                                                                            |
| `subarrays`, `interruptions`                                          | Local blocks and interruptions recorded by the model. The enclosing array may span multiple blocks.                                          |
| `C_consensus`, `D_consensus`, `evidence`                              | Model-specific box consensuses or structural evidence at array or unit level                                                                 |
| `candidate_id`, `selection_provenance`                                | Internal candidate identity and selection details. The available score or route depends on the model. A missing score is distinct from zero. |
| `supporting_architectures`, `geometry_architecture`, `member_sources` | For merged calls, the supporting architectures, geometry used to emit a particular unit, and candidate sources for that member               |

`arrays.fna` uses the array ID as its FASTA ID and includes the entire span in selected orientation, including inter-unit gaps. Its header labels this as `sequence_kind=genomic_span_including_gaps`. For a minus-strand call it contains the reverse complement of JSON `sequence_forward`. `units.fna` uses the unit ID and matches the corresponding `units.tsv` sequence. Concatenating member FASTAs can omit intervening DNA.

## Run status and audit records

- **`run.json`.** `status` progresses from `running` to `completed`, `failed` or `interrupted`. A completed run reports `records`, `arrays`, `units`, UTC times and `elapsed_seconds`. Failure records can include `failure_utc`, `error_type` and `error`. Input or dependency checks can fail before this file is created.
- **Reproducibility.** `fingerprint` identifies the input paths and contents, architecture, version, package code and models, required dependency versions and native backend. `native_backend` records the backend, load status, loaded filename and available binary digests. `output_hashes` covers exported files. `completed_records` counts processed or restored records, and `resumed_records` is the restored subset. Keep `run.json` and the internal `.checkpoints/` directory together for `--resume`.
- **`audit/selection.jsonl`.** Rows identify a record and `candidate_id`, a `decision` and its `reasons`. Additional fields can describe competing IDs, core overlap, priorities and sequence refinement. `final_array_id`, when present, joins to the exported array. A candidate can appear in multiple events. The run-level `input_candidates` counts these audit rows.
- **`audit/branch_selection.jsonl`.** Rows with `architecture=stem` or `dual` summarize the inputs and selections of that branch. A row with `architecture=sequence_refinement` records final decisions and counts for the input record. Compare those final counts with `records.tsv`. Selection scores are model outputs; the reported orientation and scores do not establish biological activity.

## Optional exports


| Output                                                 | Interpretation                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               |
| ------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `arrays.bed`, `annotation.gff3`                        | BED6 arrays have a fixed fifth column of 0. GFF3 links arrays, members and nonempty roles through`ID` and `Parent`. Both use the input FASTA record ID as the sequence name.                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| `arrays_scores.tsv`, `units_scores.tsv`                | Both use 1-based inclusive`start` and `end`. `selection_score` is the stored array score when available; `parent_array_score` repeats it for a member. An unavailable score is written as `.`. `selection_route` defaults to the array architecture when no route was stored. To join `ARRAY.memberN` to the main units table, extract the 1-based `N` from the track ID and match `(array_id, unit_index)`.                                                                                                                                                                                                 |
| SL evidence TSV (`--out` filename)                     | One row per array with SL units, including mixed arrays.`sl_units` and `arm_pair_classes` count SL units and distinct ordered arm-sequence pairs. `mean_arm_probability` averages modeled left-to-right arm pairing over units; `fraction_units_ge_0.35` gives the fraction passing that unit-level probability threshold. `coding_overlap` is the fraction of the union of SL core intervals that overlaps predicted coding sequence. `ensemble` and `location` are `pass`, `flag` or `unassessed`; `ensemble_and_location` is `retained`, `flagged` or `unassessed`. Unavailable numeric values are blank. |
| `logo_report/index.html`, `logos/*.svg`, `logos/*.eps` | Each logo summarizes the units of one array and geometry in predicted orientation; a mixed array can yield two logos. Columns align by annotated role. Total stack height is information content in bits; each letter occupies its observed fraction of the stack. The per-column called count includes only A/C/G/T observations.                                                                                                                                                                                                                                                                           |
| Excel workbook (`--out` filename)                      | The`arrays`, `units`, `parts` and `records` sheets preserve the TSV columns and coordinate conventions. IDs are text. Row overflow creates numbered continuation sheets; oversized text is split in `long_text` sheets with source row and column references.                                                                                                                                                                                                                                                                                                                                                |

When exporting tracks from multiple FASTA files, use globally unique record names or keep separate track sets. BED and GFF3 identify the reference by `fasta_id` alone. The SL evidence utility also looks up records by `fasta_id` in its supplied FASTA and checks the stored DNA digest when available. See the [README](README.md#output) for export commands.
