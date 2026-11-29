# -*- coding: utf-8 -*-
"""FASTA-only、CPU-only 的传统机器学习 Q8 二级结构预测模块。"""

from .alphabet import Q8_LABELS, Q8_TO_Q3, Q8_TO_Q4, normalize_sequence, q8_to_q3, q8_to_q4
from .features import FeatureExtractor
from .predictor import Q8Prediction, Q8Predictor

__all__ = [
    "FeatureExtractor",
    "Q8_LABELS",
    "Q8_TO_Q3",
    "Q8_TO_Q4",
    "Q8Prediction",
    "Q8Predictor",
    "normalize_sequence",
    "q8_to_q3",
    "q8_to_q4",
]
