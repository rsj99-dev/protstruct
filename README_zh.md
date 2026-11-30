<p align="center">
  <img src="docs/logo.svg" alt="protstruct logo" width="460">
</p>

# protstruct Q8 版 v0.6.0

`protstruct` 是轻量的蛋白质二级结构与结构一致性分析工具。v0.6.0 默认使用 **Tiny-TCN DSSP Q8 模型**，由 Rust 在 CPU 上推理，并提供纯 Python 标准库回退；支持 Q8/Q4/Q3、二硫键、盐桥、多序列比对、一致性评分、SVG 绘图和二级结构数据库检索。

- 版本：`0.6.0`
- Python：3.8+
- 运行依赖：无（仅 Python 标准库；可选预编译 Rust 二进制）
- 许可证：MIT

## 主要功能

- **默认 Q8 预测**
  - 标签顺序：`H G I E B T S C`
  - 20 种氨基酸 one-hot 输入，3 层带残差的膨胀卷积，共 49,416 个参数。
  - FASTA-only、CPU-only，不依赖 NumPy/PyTorch，不访问网络、PDB、MSA、PSSM 或外部数据库。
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
pip install -e .
```

模型位于：

```text
protstruct/models/q8_tiny_tcn/
```

## 使用

```powershell
protstruct examples/demo.fasta
protstruct examples/demo.fasta --states 4
protstruct examples/demo.fasta --states 3
protstruct examples/demo.fasta --threads 16 --figure consistency.svg
```

独立 Q8 输出：

```powershell
protstruct q8 predict input.fasta --out q8_results --states 8 --format all
```

Python API：

```python
from protstruct import predict_secondary_structure

q8 = predict_secondary_structure(sequence)
q4 = predict_secondary_structure(sequence, states=4)
q3 = predict_secondary_structure(sequence, states=3)
print(q8.ss, q4.ss, q3.ss)
```

## 模型性能

训练集来自 data_v3：train 1,255 条链、151,778 个残基；validation 269 条；test 276 条。

| 指标 | 结果 |
|---|---:|
| Q8 Accuracy | 54.21% |
| Q8 Macro-F1 | 0.308383 |
| Q3 Accuracy | 66.39% |
| Q4 Accuracy | 60.49% |
| 标准 SOV8（残基加权） | 59.4526 |

v0.5.0 LightGBM 模型作为历史产物保留，不再是默认引擎。

Rust CPU 基准（固定 A test 98 条链）：4 线程约 47,727 aa/s，Python 峰值 RSS 约 28 MB，模型权重约 0.20 MB。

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
PROTSTRUCT_PYTHON
PROTSTRUCT_SOFTWARE_DIR
```

## 训练

训练集和脚本独立放在 `../training_q8/`：

```powershell
python training_q8/neural_v3/train.py --model tiny_tcn --threads 4 --seed 42
python training_q8/neural_v3/evaluate.py --model tiny_tcn --threads 4
python training_q8/neural_v3/export_tiny_tcn.py
```

## 局限

这是轻量 MVP，不是高精度 Q8 预测器。I 类召回率仍很低，B 类表现较弱。预测结果用于家族级结构模式观察和候选筛选，不应解释为残基级精确结构注释。
