<p align="center">
  <img src="docs/logo.svg" alt="protstruct logo" width="460">
</p>

# protstruct Q8 edition

`protstruct` is a lightweight protein secondary-structure and consistency-analysis toolkit. Version 0.5.0 uses a **LightGBM DSSP Q8 model** and supports Q8/Q4/Q3 output, disulfide pairing, salt-bridge candidates, multiple-sequence alignment, consistency scoring, SVG plotting, and secondary-structure database search.

- Version: `0.5.0`
- Python: 3.8+
- Core dependencies: NumPy, LightGBM
- License: GPLv3

## Features

- **Default Q8 prediction**
  - Labels: `H G I E B T S C`
  - 21-residue window, 751 features, LightGBM balanced multiclass.
  - FASTA-only, CPU-only, no network/PDB/MSA/PSSM/external database access.
- **Optional Q4/Q3 output**
  - Q4: `H/G/I → H`, `E/B → E`, `T → T`, `S/C → C`
  - Q3: `H/G/I → H`, `E/B → E`, `T/S/C → C`
- **Structural features**
  - Rust batch disulfide pairing with Python fallback.
  - Salt-bridge candidates and optional PDB validation.
- **High-performance analysis**
  - Rust center-star Needleman–Wunsch alignment.
  - 1–64 threads; `0` selects visible logical CPUs.
  - Rust SVG plotting; pure-Python fallback.
- **Database search**
  - Q8 k-mer prefilter and Smith–Waterman search with Python fallback.

## Installation

```powershell
pip install -e .
```

The trained model is included under:

```text
protstruct/models/q8_lightweight_ml/
```

## Usage

```powershell
protstruct examples/demo.fasta
protstruct examples/demo.fasta --states 4
protstruct examples/demo.fasta --states 3
protstruct examples/demo.fasta --threads 16 --figure consistency.svg
```

Standalone Q8 output:

```powershell
protstruct q8 predict input.fasta --out q8_results --states 8 --format all
```

Python API:

```python
from protstruct import predict_secondary_structure

q8 = predict_secondary_structure(sequence)
q4 = predict_secondary_structure(sequence, states=4)
q3 = predict_secondary_structure(sequence, states=3)
print(q8.ss, q4.ss, q3.ss)
```

## Model performance

Training used 641 X-ray/Cryo-EM chains and 74,803 residues with RCSB 30% cluster isolation.

Independent test set: 98 chains, 11,909 residues.

| Metric | Result |
|---|---:|
| Q8 Accuracy | 52.14% |
| Q8 Macro-F1 | 0.3146 |
| Q3 Accuracy | 65.14% |
| Q4 Accuracy | 59.19% |
| Q4 Macro-F1 | 0.5380 |
| SOV99 | 84.66 |

CPU benchmark: about 4,293 aa/s with 4 threads, peak RSS about 147 MB, model about 8.1 MB.

## Rust components

The Windows binaries are included where available. Build the high-performance cores with:

```powershell
cargo build --release --manifest-path rust/protstruct_core/Cargo.toml
cargo build --release --manifest-path rust/protstruct_search/Cargo.toml
cargo build --release --manifest-path rust/protstruct_plot/Cargo.toml
```

Environment variables:

```text
PROTSTRUCT_CORE_BIN
PROTSTRUCT_SEARCH_BIN
PROTSTRUCT_PLOT_BIN
PROTSTRUCT_PYTHON
PROTSTRUCT_SOFTWARE_DIR
```

## Training

Training data and scripts are kept separately in `../training_q8/`:

```powershell
python training_q8/train.py `
  --splits training_q8/data_v2/splits `
  --out software/protstruct/models/q8_lightweight_ml `
  --report training_q8/reports/v2_training `
  --threads 4 --trees 300
```

## Limitations

This is a lightweight MVP, not a high-accuracy Q8 predictor. Class I recall remains low and class B performance is weak. Predictions are intended for family-level structural-pattern inspection and candidate filtering, not residue-level exact annotation.
