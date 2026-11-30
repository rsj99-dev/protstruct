# -*- coding: utf-8 -*-
"""Q8 标签、氨基酸字母表与 Q8/Q3 映射。"""

from __future__ import annotations

from typing import Dict

AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
ENCODING_ALPHABET = AA_ALPHABET + "X-"
AA_TO_INDEX = {aa: index for index, aa in enumerate(ENCODING_ALPHABET)}
PAD_INDEX = AA_TO_INDEX["-"]
UNKNOWN_INDEX = AA_TO_INDEX["X"]

Q8_LABELS = ("H", "G", "I", "E", "B", "T", "S", "C")
Q8_TO_INDEX = {label: index for index, label in enumerate(Q8_LABELS)}
Q8_NAMES = {
    "H": "alpha-helix",
    "G": "3_10-helix",
    "I": "pi-helix",
    "E": "extended-strand",
    "B": "beta-bridge",
    "T": "hydrogen-bonded-turn",
    "S": "bend",
    "C": "coil-or-unassigned",
}
Q8_TO_Q3 = {"H": "H", "G": "H", "I": "H", "E": "E", "B": "E", "T": "C", "S": "C", "C": "C"}
Q3_LABELS = ("H", "E", "C")
Q3_TO_INDEX = {label: index for index, label in enumerate(Q3_LABELS)}
Q4_LABELS = ("H", "E", "T", "C")
Q8_TO_Q4 = {"H": "H", "G": "H", "I": "H", "E": "E", "B": "E", "T": "T", "S": "C", "C": "C"}


def normalize_sequence(sequence: str) -> str:
    """保留残基位置，将非标准字符统一映射为 X。"""
    normalized = []
    for residue in sequence.upper():
        if residue in AA_ALPHABET or residue == "X":
            normalized.append(residue)
        else:
            normalized.append("X")
    return "".join(normalized)


def q8_to_q3(labels: str) -> str:
    return "".join(Q8_TO_Q3[label] for label in labels)


def q8_to_q4(labels: str) -> str:
    return "".join(Q8_TO_Q4[label] for label in labels)


def q8_indices(labels: str) -> list:
    return [Q8_TO_INDEX[label] for label in labels]


def q3_indices(labels: str) -> list:
    return [Q3_TO_INDEX[label] for label in q8_to_q3(labels)]


def label_counts(labels: str) -> Dict[str, int]:
    return {label: labels.count(label) for label in Q8_LABELS}
