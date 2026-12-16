# Refit and verify the frozen models

The companion `TIGR-AS_training_data_0.6.1` release contains the candidate matrices, archived fits, and numerical checks. Download and extract it beside the software directory. Run these commands from the software root with Python 3.12.

```sh
python -m pip install numpy==2.5.4 scipy==1.18.1
python training/replay.py verify --data-dir ../TIGR-AS_training_data_0.6.1
python training/replay.py refit --model M2 --data-dir ../TIGR-AS_training_data_0.6.1
python training/replay.py refit --model M2 --fit nested_0 --data-dir ../TIGR-AS_training_data_0.6.1
```

If you store the data elsewhere, pass the directory containing `matrices/`, `fits/`, and `checks/`. A layout with these three directories beside `replay.py` also works without `--data-dir`. Routine array prediction uses the deployed parameters under `tigrarraysearcher/model/` and runs independently of this download.

`verify` checks the input and parameter digests, scores the held-out rows, and compares AUROC and average precision with the archived values at an absolute tolerance of 10⁻¹². Use `--model M1` through `--model M4` to check one estimator. `refit` recomputes one fit and compares its canonical parameter SHA-256 with the archived value. The default is `full_train`. All four models support `oof_0` through `oof_4` for single-fold exclusion. M2 also supports `nested_0` through `nested_4` for two-fold exclusion. Both commands print their results as JSON, one object per model.

The study reproduced all four full-training parameter digests, one nested M2 digest, and all four held-out AUROC and average precision values on Windows x86-64 with CPython 3.12.14 and the dependency versions above. Numerical libraries, BLAS builds, and platform differences can affect a refit digest. Numerical replay starts at the archived candidate matrices. The study discarded the temporary M4 candidate pools produced before sampling, which limits replay from raw genomes.
