# -*- coding: utf-8 -*-
"""FASTA-only、CPU-only 的 Tiny-TCN Q8 二级结构预测模块。"""

from .alphabet import Q8_LABELS, Q8_TO_Q3, Q8_TO_Q4, normalize_sequence, q8_to_q3, q8_to_q4
from .factory import MODEL_CHOICES, create_q8_predictor
from .predictor import Q8Prediction, Q8Predictor

__all__ = [
    "FeatureExtractor", "LargeQ8Predictor", "MultiscaleFeatureExtractor",
    "MODEL_CHOICES",
    "Q8_LABELS",
    "Q8_TO_Q3",
    "Q8_TO_Q4",
    "Q8Prediction",
    "Q8Predictor",
    "create_q8_predictor",
    "normalize_sequence",
    "q8_to_q3",
    "q8_to_q4",
]


def __getattr__(name):
    if name == "FeatureExtractor":
        from .features import FeatureExtractor
        return FeatureExtractor
    if name == "MultiscaleFeatureExtractor":
        from .features_v2 import MultiscaleFeatureExtractor
        return MultiscaleFeatureExtractor
    if name == "LargeQ8Predictor":
        from .large_predictor import LargeQ8Predictor
        return LargeQ8Predictor
    raise AttributeError(name)
