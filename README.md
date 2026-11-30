<p align="center">
  <img src="docs/logo.svg" alt="protstruct logo" width="460">
</p>

# protstruct Q8 edition v0.6.0

`protstruct` is a lightweight protein secondary-structure and consistency-analysis toolkit. Version 0.6.0 uses a **Tiny-TCN DSSP Q8 model** with Rust CPU inference and a pure-Python standard-library fallback. It supports Q8/Q4/Q3 output, disulfide pairing, salt-bridge candidates, multiple-sequence alignment, consistency scoring, SVG plotting, and secondary-structure database search.

- Version: `0.6.0`
- Python: 3.8+
- Runtime dependencies: none (Python standard library; optional prebuilt Rust binary)
- License: MIT

## Features

- **Default Q8 prediction**
  - Labels: `H G I E B T S C`
  - 20-aa one-hot input, three dilated residual convolution blocks, 49,416 parameters.
  - FASTA-only, CPU-only, no NumPy/PyTorch/network/PDB/MSA/PSSM/external database access.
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
protstruct/models/q8_tiny_tcn/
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

Training used 1,255 chains and 151,778 residues from data_v3; validation used 269 chains and test used 276 chains.

| Metric | Result |
|---|---:|
| Q8 Accuracy | 54.21% |
| Q8 Macro-F1 | 0.308383 |
| Q3 Accuracy | 66.39% |
| Q4 Accuracy | 60.49% |
| Standard SOV8 (residue-weighted) | 59.4526 |

The v0.5.0 LightGBM model is retained as a historical artifact and is no longer the default engine.

Rust CPU benchmark on the fixed 98-chain A test workload: about 47,727 aa/s with 4 threads, peak Python RSS about 28 MB, model payload about 0.20 MB.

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
python training_q8/neural_v3/train.py --model tiny_tcn --threads 4 --seed 42
python training_q8/neural_v3/evaluate.py --model tiny_tcn --threads 4
python training_q8/neural_v3/export_tiny_tcn.py
```

## Limitations

This is a lightweight MVP, not a high-accuracy Q8 predictor. Class I recall remains low and class B performance is weak. Predictions are intended for family-level structural-pattern inspection and candidate filtering, not residue-level exact annotation.
