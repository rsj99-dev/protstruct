<p align="center">
  <img src="docs/logo.png" alt="protstruct logo" width="460">
</p>

# protstruct v1.0.0

`protstruct` 是蛋白质二级结构与结构一致性分析工具。v1.0.0 是统一的双模型包：默认 **Tiny-TCN 轻量版**（Rust CPU 推理，零外部依赖）和可选 **MS-ResNet-BiGRU 大型版**（ONNX Runtime，面向工作站/服务器）。两者共用同一 FASTA、Q8/Q4/Q3 输出及下游分析流程。

- 版本：`1.0.0`
- Python：3.8+
- 轻量版运行依赖：无（仅 Python 标准库；可选预编译 Rust 二进制）
- 大型版可选依赖：NumPy、ONNX Runtime
- 许可证：MIT

## 主要功能

- **轻量版 Q8 预测（默认）**
  - 标签顺序：`H G I E B T S C`
  - Tiny-TCN，49,416 参数，模型约 0.20 MB。
  - FASTA-only、CPU-only，不依赖 NumPy/PyTorch，不访问网络、PDB、MSA、PSSM 或外部数据库。
- **大型版 Q8 预测（可选）**
  - MS-ResNet-BiGRU，8,390,235 参数，ONNX 模型约 32 MB。
  - 多尺度膨胀残差卷积、双向 GRU、Q8/Q3 多任务训练。
  - 仅在 `--model large` 时加载 NumPy 和 ONNX Runtime。
- **可选 Q4/Q3**
  - Q4：`H/G/I → H`、`E/B → E`、`T → T`、`S/C → C`
  - Q3：`H/G/I → H`、`E/B → E`、`T/S/C → C`
- **结构特征**
  - Rust 批量二硫键配对，Python 回退。
  - 盐桥候选和可选 PDB 验证。
- **高性能分析**
  - Rust center-star Needleman–Wunsch 比对。
  - 1–64 线程，`0` 自动选择。
  - Rust SVG 绘图，Python 回退。
- **数据库检索**
  - Q8 k-mer 预筛和 Smith–Waterman 检索。

## 安装

```powershell
# 仅轻量版，零外部运行时依赖
pip install -e .

# 启用可选大型模型
pip install -e ".[large]"
```

模型位于：

```text
protstruct/models/q8_tiny_tcn/        # 默认轻量模型
protstruct/models/q8_large_msresbigru/ # 可选大型 ONNX 模型
```

## 使用

```powershell
# 默认轻量版
protstruct examples/demo.fasta

# 大型模型
protstruct examples/demo.fasta --model large

protstruct examples/demo.fasta --states 4
protstruct examples/demo.fasta --states 3 --model large
protstruct examples/demo.fasta --threads 16 --figure consistency.svg
```

独立 Q8 输出：

```powershell
protstruct q8 predict input.fasta --out q8_results --states 8 --format all
protstruct q8 predict input.fasta --engine large --out q8_large_results --states 3
```

大型模型目录可通过 `--large-model-dir` 或环境变量 `PROTSTRUCT_LARGE_MODEL_DIR` 覆盖。

Python API：

```python
from protstruct import predict_secondary_structure

q8_lite = predict_secondary_structure(sequence)
q8_large = predict_secondary_structure(sequence, model="large")
q3_large = predict_secondary_structure(sequence, states=3, model="large")
print(q8_lite.ss, q8_large.ss, q3_large.ss)
```

## 模型性能

两模型均使用 data_pn12 训练：96,250 条训练链、20,655,648 个残基；validation 206 条；官方 CASP12 test 17 条。

### CASP12 test

| 指标 | Tiny-TCN（lite） | MS-ResNet-BiGRU（large） |
|---|---:|---:|
| Q8 Accuracy | 55.50% | **57.44%** |
| Q8 Macro-F1 | 0.323986 | **0.349526** |
| Q3 Accuracy | 65.47% | **68.78%** |
| Q4 Accuracy | 59.61% | **63.49%** |
| 标准 SOV8（残基加权） | 62.0361 | **60.7074** |

### 独立外部测试（271 条链，剔除 5 条精确重合）

| 指标 | Tiny-TCN（lite） | MS-ResNet-BiGRU（large） |
|---|---:|---:|
| Q8 Accuracy | 56.56% | **61.22%** |
| Q8 Macro-F1 | 0.319519 | **0.367113** |
| Q3 Accuracy | 68.57% | **74.08%** |

大型模型使用 ONNX Runtime FP32 推理，已在长度 17/200/600 aa 上与 PyTorch logits 校验，最大偏差不超过 \(8.6\times10^{-6}\)。

轻量版 Rust CPU 基准（固定 A test 98 条链）：4 线程约 47,727 aa/s，Python 峰值 RSS 约 28 MB，模型约 0.20 MB。

## Rust 核心

保留 0.4.0 的高性能 Rust 对齐、二硫键和 SVG 核心：

```powershell
cargo build --release --manifest-path rust/protstruct_core/Cargo.toml
cargo build --release --manifest-path rust/protstruct_search/Cargo.toml
cargo build --release --manifest-path rust/protstruct_plot/Cargo.toml
```

环境变量：

```text
PROTSTRUCT_CORE_BIN
PROTSTRUCT_SEARCH_BIN
PROTSTRUCT_PLOT_BIN
PROTSTRUCT_LARGE_MODEL_DIR
PROTSTRUCT_LARGE_PROVIDER
PROTSTRUCT_PYTHON
PROTSTRUCT_SOFTWARE_DIR
```

## 训练

训练脚本与 data_pn12 数据集保留在开发仓库的 `psipred_version/training_q8/`，不随本发布包分发。两档模型均使用 PyTorch 离线训练，并分别导出为本包内的 `model.bin`（轻量）与 `model.onnx`（大型）。默认轻量运行时不需要 PyTorch 或 NumPy；大型 ONNX 推理仅需要可选的 NumPy 和 ONNX Runtime。

## 局限

轻量版是边缘设备用的低资源模型；大型版精度更高，但仍明显低于基于 MSA/语言模型的方法。I 类召回率仍偏低，B 类表现较弱。预测结果用于家族级结构模式观察和候选筛选，不应解释为残基级精确结构注释。
