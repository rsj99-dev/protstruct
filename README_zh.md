<p align="center">
  <img src="docs/logo.svg" alt="protstruct logo" width="460">
</p>

# protstruct Q8 版 v0.5.0

`protstruct` 是轻量的蛋白质二级结构与结构一致性分析工具。v0.5.0 默认使用 **LightGBM DSSP Q8 模型**，支持 Q8/Q4/Q3、二硫键、盐桥、多序列比对、一致性评分、SVG 绘图和二级结构数据库检索。

- 版本：`0.5.0`
- Python：3.8+
- 核心依赖：NumPy、LightGBM
- 许可证：GPLv3

## 主要功能

- **默认 Q8 预测**
  - 标签顺序：`H G I E B T S C`
  - 21 残基窗口、751 维特征、LightGBM balanced 多分类。
  - FASTA-only、CPU-only，不访问网络、PDB、MSA、PSSM 或外部数据库。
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
protstruct/models/q8_lightweight_ml/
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

训练数据为 641 条 X-ray/Cryo-EM 链、74,803 个残基，按 RCSB 30% 同源簇隔离。

独立测试集：98 条链、11,909 个残基。

| 指标 | 结果 |
|---|---:|
| Q8 Accuracy | 52.14% |
| Q8 Macro-F1 | 0.3146 |
| Q3 Accuracy | 65.14% |
| Q4 Accuracy | 59.19% |
| Q4 Macro-F1 | 0.5380 |
| SOV99 | 84.66 |

CPU 基准：4 线程约 4,293 aa/s，峰值 RSS 约 147 MB，模型约 8.1 MB。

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
python training_q8/train.py `
  --splits training_q8/data_v2/splits `
  --out software/protstruct/models/q8_lightweight_ml `
  --report training_q8/reports/v2_training `
  --threads 4 --trees 300
```

## 局限

这是轻量 MVP，不是高精度 Q8 预测器。I 类召回率仍很低，B 类表现较弱。预测结果用于家族级结构模式观察和候选筛选，不应解释为残基级精确结构注释。
