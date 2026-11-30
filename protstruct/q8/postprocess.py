# -*- coding: utf-8 -*-
"""可选的一阶 Q8 状态转移 Viterbi 后处理，仅使用 Python 标准库。"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import List, Sequence

from .alphabet import Q8_LABELS


def estimate_transition_matrix(label_sequences: Sequence[str], smoothing: float = 1.0) -> List[List[float]]:
    counts = [[float(smoothing) for _ in range(8)] for _ in range(8)]
    for labels in label_sequences:
        for first, second in zip(labels, labels[1:]):
            counts[Q8_LABELS.index(first)][Q8_LABELS.index(second)] += 1.0
    return [[value / sum(row) for value in row] for row in counts]


def save_transition_matrix(path: Path, matrix: Sequence[Sequence[float]]) -> None:
    values = matrix.tolist() if hasattr(matrix, "tolist") else matrix
    payload = {"label_order": list(Q8_LABELS), "matrix": values}
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def load_transition_matrix(path: Path) -> List[List[float]]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("label_order") != list(Q8_LABELS):
        raise ValueError("Transition matrix label order mismatch")
    matrix = payload["matrix"]
    if len(matrix) != 8 or any(len(row) != 8 for row in matrix):
        raise ValueError("Invalid transition matrix")
    if any(not math.isfinite(float(value)) for row in matrix for value in row):
        raise ValueError("Invalid transition matrix")
    return [[float(value) for value in row] for row in matrix]


def viterbi(probabilities: Sequence[Sequence[float]], transition: Sequence[Sequence[float]],
            strength: float = 1.0) -> List[int]:
    if len(probabilities) == 0:
        return []
    if any(len(row) != 8 for row in probabilities):
        raise ValueError("Expected probability matrix with 8 columns")
    if strength <= 0:
        return [max(range(8), key=lambda index: float(row[index])) for row in probabilities]
    scores = [math.log(max(float(value), 1e-12)) for value in probabilities[0]]
    backpointers = [[0] * 8 for _ in probabilities]
    for position in range(1, len(probabilities)):
        next_scores = [0.0] * 8
        for current in range(8):
            candidates = [scores[previous] + strength * math.log(max(float(transition[previous][current]), 1e-12))
                          for previous in range(8)]
            previous = max(range(8), key=lambda index: candidates[index])
            backpointers[position][current] = previous
            next_scores[current] = candidates[previous] + math.log(max(float(probabilities[position][current]), 1e-12))
        scores = next_scores
    states = [0] * len(probabilities)
    states[-1] = max(range(8), key=lambda index: scores[index])
    for position in range(len(probabilities) - 1, 0, -1):
        states[position - 1] = backpointers[position][states[position]]
    return states
