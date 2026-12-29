# -*- coding: utf-8 -*-
"""轻量 Tiny-TCN 与可选大型 ONNX 模型的统一构造入口。"""

from __future__ import annotations

from typing import Optional

from .predictor import Q8Predictor

MODEL_CHOICES = ("lite", "large")
_LITE_ALIASES = {"lite", "tiny", "tiny_tcn"}
_LARGE_ALIASES = {"large", "ms_resnet_bigru", "msresbigru"}


def create_q8_predictor(model: str = "lite", model_dir: Optional[str] = None,
                        threads: int = 4, transition_strength: Optional[float] = None,
                        chunk_size: int = 20000):
    """按名称创建预测器；large 的依赖仅在选择该模式时导入。"""
    name = model.lower()
    if name in _LITE_ALIASES:
        return Q8Predictor(model_dir=model_dir, threads=threads,
                           transition_strength=transition_strength, chunk_size=chunk_size)
    if name in _LARGE_ALIASES:
        from .large_predictor import LargeQ8Predictor

        return LargeQ8Predictor(model_dir=model_dir, threads=threads,
                                transition_strength=transition_strength)
    raise ValueError("Unknown Q8 model: %s (expected lite or large)" % model)
