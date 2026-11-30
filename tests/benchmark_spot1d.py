# -*- coding: utf-8 -*-
"""在 data_v3 独立测试集上对比 SPOT-1D-Single 与 protstruct。

用法：
    python tests/benchmark_spot1d.py --repeats 3 --threads 4

两个 worker 都只执行二级结构推理，计时包含进程启动、依赖导入、输入读取、
模型加载和预测，不包含结果写盘。内存为 worker 及其子进程 RSS 之和的采样峰值。
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parents[1]
SPOT_ROOT = WORKSPACE / "SPOT-1D-Single-master"
DATA_PATH = ROOT.parent / "training_q8" / "data_v3" / "splits" / "test.jsonl"
OUTPUT_ROOT = ROOT / "benchmark_results" / "spot1d_data_v3"
Q8_LABELS = "HGIBETSC"
Q3_LABELS = "HEC"
Q8_TO_Q3 = {"H": "H", "G": "H", "I": "H", "E": "E", "B": "E", "T": "C", "S": "C", "C": "C"}

try:
    import psutil
except ImportError:
    psutil = None


def load_records() -> List[dict]:
    records = [json.loads(line) for line in DATA_PATH.read_text(encoding="utf-8").splitlines() if line.strip()]
    for record in records:
        if len(record["sequence"]) != len(record["q8"]):
            raise ValueError("序列与标签长度不一致：%s" % record["id"])
        if set(record["q8"]) - set(Q8_LABELS):
            raise ValueError("未知 Q8 标签：%s" % record["id"])
    return records


def q8_to_q3(labels: str) -> str:
    return "".join(Q8_TO_Q3[label] for label in labels)


def prepare_fasta(records: Sequence[dict]) -> Path:
    directory = OUTPUT_ROOT / "fasta"
    directory.mkdir(parents=True, exist_ok=True)
    for record in records:
        (directory / (record["id"] + ".fasta")).write_text(
            ">%s\n%s\n" % (record["id"], record["sequence"]), encoding="utf-8"
        )
    return directory


def run_spot(records: Sequence[dict], fasta_dir: Path, threads: int) -> dict:
    # PyTorch 2.4 在当前 Python 3.8/Windows 组合下无法用中文绝对路径加载 JIT。
    os.chdir(str(SPOT_ROOT / "jits"))
    sys.path.insert(0, str(SPOT_ROOT))
    import torch
    from dataset.dataset_inference import ProteinDataset, text_collate_fn
    from main import classification
    from spot1d_single import load_ensemble

    torch.set_num_threads(threads)
    torch.set_num_interop_threads(1)
    paths = [str(fasta_dir / (record["id"] + ".fasta")) for record in records]
    loader = torch.utils.data.DataLoader(
        ProteinDataset(paths), batch_size=1, collate_fn=text_collate_fn
    )
    from dataset.data_functions import pickle_load

    means = torch.tensor(pickle_load(SPOT_ROOT / "means_single.pkl"), dtype=torch.float32)
    stds = torch.tensor(pickle_load(SPOT_ROOT / "stds_single.pkl"), dtype=torch.float32)
    models = load_ensemble(Path("."), "class", "cpu")
    output = classification(loader, *models, means, stds, "cpu")
    names, sequences, ss3, ss8, _, _ = output
    predictions = {
        name: {"sequence": "".join(str(value) for value in seq[:, 0]),
               "q3": "".join(str(value) for value in labels[:, 0]),
               "q8": "".join(str(value) for value in eight[:, 0])}
        for name, seq, labels, eight in zip(names, sequences, ss3, ss8)
    }
    return {
        "backend": "PyTorch JIT CPU ensemble (3 classification models)",
        "torch_version": torch.__version__,
        "predictions": predictions,
    }


def run_protstruct(records: Sequence[dict], threads: int) -> dict:
    sys.path.insert(0, str(ROOT))
    from protstruct.q8.predictor import Q8Predictor
    from protstruct.rust_core import _core_binary

    class Record:
        def __init__(self, item: dict) -> None:
            self.identifier = item["id"]
            self.sequence = item["sequence"]

    predictor = Q8Predictor(threads=threads)
    output = predictor.predict_records([Record(record) for record in records])
    if predictor.backend != "rust":
        raise RuntimeError("预期使用 Rust 核心，实际为 %s" % predictor.backend)
    predictions = {
        record["id"]: {"sequence": item.sequence, "q3": item.q3, "q8": item.q8}
        for record, item in zip(records, output)
    }
    return {
        "backend": "Rust Tiny-TCN CPU",
        "core_binary": _core_binary(),
        "model_version": predictor.metadata["model_version"],
        "predictions": predictions,
    }


def tree_rss(process) -> int:
    if psutil is None:
        return 0
    try:
        total = process.memory_info().rss
        for child in process.children(recursive=True):
            try:
                total += child.memory_info().rss
            except psutil.Error:
                pass
        return total
    except psutil.Error:
        return 0


def run_worker(tool: str, threads: int) -> None:
    records = load_records()
    fasta_dir = prepare_fasta(records)
    started = time.perf_counter()
    if tool == "spot1d":
        result = run_spot(records, fasta_dir, threads)
    elif tool == "protstruct":
        result = run_protstruct(records, threads)
    else:
        raise ValueError(tool)
    result["elapsed_seconds"] = time.perf_counter() - started
    expected = {record["id"] for record in records}
    if set(result["predictions"]) != expected:
        raise RuntimeError("预测结果 ID 不完整")
    for record in records:
        prediction = result["predictions"][record["id"]]
        if prediction["sequence"] != record["sequence"]:
            raise RuntimeError("预测序列与输入不一致：%s" % record["id"])
        if len(prediction["q3"]) != len(record["sequence"]) or len(prediction["q8"]) != len(record["sequence"]):
            raise RuntimeError("预测标签长度不一致：%s" % record["id"])
    print(json.dumps(result, ensure_ascii=False))


def run_parent(args: argparse.Namespace) -> None:
    if psutil is None:
        raise RuntimeError("需要 psutil 才能采集峰值内存")
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    records = load_records()
    environment = os.environ.copy()
    environment.update({
        "CUDA_VISIBLE_DEVICES": "",
        "OMP_NUM_THREADS": str(args.threads),
        "MKL_NUM_THREADS": str(args.threads),
        "OPENBLAS_NUM_THREADS": str(args.threads),
        "NUMEXPR_NUM_THREADS": str(args.threads),
        "PYTHONHASHSEED": "0",
        "PYTHONIOENCODING": "utf-8",
    })
    timings: Dict[str, List[float]] = {"spot1d": [], "protstruct": []}
    peaks: Dict[str, List[float]] = {"spot1d": [], "protstruct": []}
    artifacts: Dict[str, dict] = {}
    # 交替顺序执行，降低缓存、温度和降频对某一工具的固定偏向。
    order = ["spot1d", "protstruct"] if args.repeats % 2 == 0 else ["protstruct", "spot1d"]
    for repeat in range(args.repeats):
        for tool in order if repeat % 2 == 0 else list(reversed(order)):
            command = [
                sys.executable, str(Path(__file__).resolve()), "--worker", tool,
                "--threads", str(args.threads),
            ]
            started = time.perf_counter()
            # 预测 JSON 可能超过 Windows 管道缓冲区，必须边运行边写盘，避免父子死锁。
            log_path = OUTPUT_ROOT / ("%s_repeat%d.log" % (tool, repeat + 1))
            with log_path.open("w", encoding="utf-8") as log_handle:
                process = subprocess.Popen(
                    command, stdout=log_handle, stderr=subprocess.STDOUT, env=environment,
                )
                monitored = psutil.Process(process.pid)
                peak = 0
                while process.poll() is None:
                    peak = max(peak, tree_rss(monitored))
                    time.sleep(0.01)
                wall = time.perf_counter() - started
            log_text = log_path.read_text(encoding="utf-8", errors="replace")
            if process.returncode != 0:
                raise RuntimeError("%s worker 失败：\n%s" % (tool, log_text))
            result = json.loads(log_text.strip().splitlines()[-1])
            timings[tool].append(wall)
            peaks[tool].append(peak / (1024 * 1024))
            artifacts[tool] = result
            print(
                "repeat=%d %-10s wall=%8.3fs inference=%8.3fs peak=%8.1f MiB"
                % (repeat + 1, tool, wall, result["elapsed_seconds"], peaks[tool][-1]),
                flush=True,
            )

    predictions = {tool: artifacts[tool].pop("predictions") for tool in artifacts}
    for tool, values in predictions.items():
        (OUTPUT_ROOT / (tool + "_predictions.json")).write_text(
            json.dumps(values, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    metrics = evaluate(records, predictions)
    report = {
        "dataset": {
            "path": str(DATA_PATH),
            "sha256": hashlib.sha256(DATA_PATH.read_bytes()).hexdigest(),
            "chains": len(records),
            "residues": sum(len(record["sequence"]) for record in records),
            "min_length": min(len(record["sequence"]) for record in records),
            "max_length": max(len(record["sequence"]) for record in records),
            "scope": "protstruct held-out test; SPOT training-overlap not audited",
        },
        "protocol": {
            "device": "CPU", "threads": args.threads, "repeats": args.repeats,
            "timing_scope": "process startup + imports + input + model loading + SS inference",
            "memory_scope": "sampled peak sum of worker and descendant process RSS",
            "sampling_interval_seconds": 0.01,
            "task_scope": "secondary structure only; SPOT regression heads not run",
            "primary_f1": "residue-pooled macro-F1",
        },
        "environment": {
            "python": sys.version, "platform": platform.platform(),
            "cpu_count": os.cpu_count(), "spot1d": artifacts["spot1d"],
            "protstruct": artifacts["protstruct"],
        },
        "runtime": {
            tool: {
                "wall_seconds": timings[tool],
                "wall_median_seconds": statistics.median(timings[tool]),
                "inference_seconds": artifacts[tool]["elapsed_seconds"],
                "peak_rss_mib": peaks[tool],
                "peak_rss_median_mib": statistics.median(peaks[tool]),
            }
            for tool in timings
        },
        "metrics": metrics,
    }
    (OUTPUT_ROOT / "benchmark_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    write_metric_csv(report)
    print_summary(report)


def classification_metrics(truth: Sequence[str], predicted: Sequence[str], labels: str) -> dict:
    if len(truth) != len(predicted):
        raise ValueError("真值与预测长度不同")
    per_class = {}
    f1_values = []
    for label in labels:
        tp = sum(actual == label and guess == label for actual, guess in zip(truth, predicted))
        fp = sum(actual != label and guess == label for actual, guess in zip(truth, predicted))
        fn = sum(actual == label and guess != label for actual, guess in zip(truth, predicted))
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        per_class[label] = {
            "precision": precision, "recall": recall, "f1": f1,
            "support": tp + fn, "predicted_count": tp + fp,
        }
        f1_values.append(f1)
    total = len(truth)
    return {
        "accuracy": sum(actual == guess for actual, guess in zip(truth, predicted)) / total,
        "macro_f1": statistics.mean(f1_values),
        "weighted_f1": sum(per_class[label]["f1"] * per_class[label]["support"] for label in labels) / total,
        "per_class": per_class,
    }


def evaluate(records: Sequence[dict], tools: Dict[str, dict]) -> dict:
    truth_q8 = "".join(record["q8"] for record in records)
    truth_q3 = q8_to_q3(truth_q8)
    results = {}
    for tool, predictions in tools.items():
        native_q8 = "".join(predictions[record["id"]]["q8"] for record in records)
        native_q3 = "".join(predictions[record["id"]]["q3"] for record in records)
        results[tool] = {
            "q8_native": classification_metrics(truth_q8, native_q8, Q8_LABELS),
            "q3_native": classification_metrics(truth_q3, native_q3, Q3_LABELS),
            "q3_derived_from_q8": classification_metrics(truth_q3, q8_to_q3(native_q8), Q3_LABELS),
            "protein_mean_accuracy_q3": statistics.mean(
                sum(a == b for a, b in zip(q8_to_q3(record["q8"]), predictions[record["id"]]["q3"]))
                / len(record["sequence"])
                for record in records
            ),
        }
    return results


def write_metric_csv(report: dict) -> None:
    path = OUTPUT_ROOT / "metrics.csv"
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["tool", "task", "accuracy", "macro_f1", "weighted_f1"])
        for tool, result in report["metrics"].items():
            for task in ("q3_native", "q8_native", "q3_derived_from_q8"):
                writer.writerow([
                    tool, task, "%.8f" % result[task]["accuracy"],
                    "%.8f" % result[task]["macro_f1"], "%.8f" % result[task]["weighted_f1"],
                ])


def print_summary(report: dict) -> None:
    print("\n共同测试集：%d 条链，%d 个残基" % (
        report["dataset"]["chains"], report["dataset"]["residues"]
    ))
    for tool in ("spot1d", "protstruct"):
        runtime = report["runtime"][tool]
        print("%s： wall 中位数 %.3f s，峰值 RSS 中位数 %.1f MiB" % (
            tool, runtime["wall_median_seconds"], runtime["peak_rss_median_mib"]
        ))
        for task in ("q3_native", "q8_native"):
            metric = report["metrics"][tool][task]
            print("  %s：Accuracy %.4f，Macro-F1 %.4f，Weighted-F1 %.4f" % (
                task, metric["accuracy"], metric["macro_f1"], metric["weighted_f1"]
            ))
    print("结果目录：%s" % OUTPUT_ROOT)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", choices=("spot1d", "protstruct"))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if not 1 <= args.threads <= 64 or not 1 <= args.repeats <= 10:
        parser.error("threads 应为 1–64，repeats 应为 1–10")
    if args.worker:
        run_worker(args.worker, args.threads)
    else:
        run_parent(args)


if __name__ == "__main__":
    main()
