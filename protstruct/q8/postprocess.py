# -*- coding: utf-8 -*-
"""可选的一阶 Q8 状态转移 Viterbi 后处理。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Optional, Sequence

import numpy as np

from .alphabet import Q8_LABELS


def estimate_transition_matrix(label_sequences: Sequence[str], smoothing: float = 1.0) -> np.ndarray:
    counts = np.full((8, 8), smoothing, dtype=np.float64)
    for labels in label_sequences:
        for first, second in zip(labels, labels[1:]):
            counts[Q8_LABELS.index(first), Q8_LABELS.index(second)] += 1.0
    probabilities = counts / counts.sum(axis=1, keepdims=True)
    return probabilities


def save_transition_matrix(path: Path, matrix: np.ndarray) -> None:
    payload = {"label_order": list(Q8_LABELS), "matrix": matrix.tolist()}
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def load_transition_matrix(path: Path) -> np.ndarray:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("label_order") != list(Q8_LABELS):
        raise ValueError("Transition matrix label order mismatch")
    matrix = np.asarray(payload["matrix"], dtype=np.float64)
    if matrix.shape != (8, 8) or not np.isfinite(matrix).all():
        raise ValueError("Invalid transition matrix")
    return matrix


def viterbi(probabilities: np.ndarray, transition: np.ndarray, strength: float = 1.0) -> np.ndarray:
    if probabilities.ndim != 2 or probabilities.shape[1] != 8:
        raise ValueError("Expected probability matrix with 8 columns")
    if len(probabilities) == 0:
        return np.empty(0, dtype=np.int32)
    if strength <= 0:
        return probabilities.argmax(axis=1).astype(np.int32)
    emission = np.log(np.clip(probabilities, 1e-12, 1.0))
    log_transition = strength * np.log(np.clip(transition, 1e-12, 1.0))
    scores = emission[0].copy()
    backpointers = np.zeros((len(probabilities), 8), dtype=np.int32)
    for position in range(1, len(probabilities)):
        candidates = scores[:, None] + log_transition
        backpointers[position] = candidates.argmax(axis=0)
        scores = candidates[backpointers[position], np.arange(8)] + emission[position]
    states = np.zeros(len(probabilities), dtype=np.int32)
    states[-1] = scores.argmax()
    for position in range(len(probabilities) - 1, 0, -1):
        states[position - 1] = backpointers[position, states[position]]
    return states
