<p align="center">
  <img src="docs/logo.png" alt="protstruct logo" width="460">
</p>

# protstruct v1.0.0

`protstruct` is a protein secondary-structure and consistency-analysis toolkit. Version 1.0.0 is a unified dual-model package: the default **Tiny-TCN lite model** (Rust CPU inference, zero external runtime dependencies) and an optional **MS-ResNet-BiGRU large model** (ONNX Runtime, for workstations and servers). Both share the same FASTA input, Q8/Q4/Q3 output, and downstream analysis pipeline.

- Version: `1.0.0`
- Python: 3.8+
- Lite runtime dependencies: none (Python standard library; optional prebuilt Rust binaries)
- Large optional dependencies: NumPy and ONNX Runtime
- License: MIT

## Features

- **Lite Q8 prediction (default)**
  - Labels: `H G I E B T S C`
  - Tiny-TCN, 49,416 parameters, about 0.20 MB.
  - FASTA-only, CPU-only, no NumPy/PyTorch/network/PDB/MSA/PSSM/external database access.
- **Large Q8 prediction (optional)**
  - MS-ResNet-BiGRU, 8,390,235 parameters, about 32 MB ONNX payload.
  - Multi-scale dilated residual convolutions, bidirectional GRU, and Q8/Q3 multi-task training.
  - NumPy and ONNX Runtime are imported only when `--model large` is selected.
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
# Lite only: zero external runtime dependencies
pip install -e .

# Enable the optional large model
pip install -e ".[large]"
```

The models are included under:

```text
protstruct/models/q8_tiny_tcn/        # default lite model
protstruct/models/q8_large_msresbigru/ # optional large ONNX model
```

## Usage

```powershell
# Default lite model
protstruct examples/demo.fasta

# Large model
protstruct examples/demo.fasta --model large

protstruct examples/demo.fasta --states 4
protstruct examples/demo.fasta --states 3 --model large
protstruct examples/demo.fasta --threads 16 --figure consistency.svg
```

Standalone Q8 output:

```powershell
protstruct q8 predict input.fasta --out q8_results --states 8 --format all
protstruct q8 predict input.fasta --engine large --out q8_large_results --states 3
```

The large model directory can be overridden with `--large-model-dir` or `PROTSTRUCT_LARGE_MODEL_DIR`.

Python API:

```python
from protstruct import predict_secondary_structure

q8_lite = predict_secondary_structure(sequence)
q8_large = predict_secondary_structure(sequence, model="large")
q3_large = predict_secondary_structure(sequence, states=3, model="large")
print(q8_lite.ss, q8_large.ss, q3_large.ss)
```

## Model performance

Both models were trained on data_pn12: 96,250 training chains, 20,655,648 residues, 206 validation chains, and 17 official CASP12 test chains.

### CASP12 test

| Metric | Tiny-TCN (lite) | MS-ResNet-BiGRU (large) |
|---|---:|---:|
| Q8 Accuracy | 55.50% | **57.44%** |
| Q8 Macro-F1 | 0.323986 | **0.349526** |
| Q3 Accuracy | 65.47% | **68.78%** |
| Q4 Accuracy | 59.61% | **63.49%** |
| Standard SOV8 (residue-weighted) | 62.0361 | **60.7074** |

### Independent external test (271 chains, 5 exact overlaps removed)

| Metric | Tiny-TCN (lite) | MS-ResNet-BiGRU (large) |
|---|---:|---:|
| Q8 Accuracy | 56.56% | **61.22%** |
| Q8 Macro-F1 | 0.319519 | **0.367113** |
| Q3 Accuracy | 68.57% | **74.08%** |

The large model uses FP32 ONNX Runtime inference. ONNX and PyTorch logits agree within \(8.6\times10^{-6}\) at lengths 17, 200, and 600 aa.

Lite Rust CPU benchmark on the fixed 98-chain A test workload: about 47,727 aa/s with 4 threads, peak Python RSS about 28 MB, model payload about 0.20 MB.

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
PROTSTRUCT_LARGE_MODEL_DIR
PROTSTRUCT_LARGE_PROVIDER
PROTSTRUCT_PYTHON
PROTSTRUCT_SOFTWARE_DIR
```

## Training

Training scripts and the data_pn12 dataset are maintained in the development repository (`psipred_version/training_q8/`) and are not included in this distribution. Both models were trained with PyTorch; the checkpoints were exported to the compact `model.bin` (lite) and `model.onnx` (large) files shipped here. PyTorch is used only for offline training and ONNX export. The default lite runtime requires neither PyTorch nor NumPy; the optional large runtime requires NumPy and ONNX Runtime.

## Limitations

The lite model targets edge devices; the large model is more accurate but still below MSA- or protein-language-model-based methods. Class I recall remains low and class B performance is weak. Predictions are intended for family-level structural-pattern inspection and candidate filtering, not residue-level exact annotation.
