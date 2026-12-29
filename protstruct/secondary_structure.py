"""基于 Tiny-TCN/MS-ResNet-BiGRU 的二级结构预测，支持 Q8/Q4/Q3 输出。"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, List, Optional, Sequence

from .q8.alphabet import Q3_LABELS, Q4_LABELS, Q8_LABELS, Q8_NAMES
from .q8.factory import create_q8_predictor
from .q8.predictor import Q8Prediction

SS_NAMES = dict(Q8_NAMES)
SS_ORDER = Q8_LABELS


@dataclass
class Region:
    """连续的同类型二级结构区段，坐标为 1-based 闭区间。"""

    kind: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def __str__(self) -> str:
        return "%s %d-%d" % (SS_NAMES.get(self.kind, self.kind), self.start, self.end)


@dataclass
class SecondaryStructure:
    """单条序列的二级结构预测结果。"""

    sequence: str
    ss: str
    regions: List[Region] = field(default_factory=list)
    mode: int = 8
    probabilities: Optional[Sequence[Sequence[float]]] = None
    confidence: Optional[Sequence[float]] = None
    raw_q8: Optional[str] = None

    @property
    def state_order(self):
        return {8: Q8_LABELS, 4: Q4_LABELS, 3: Q3_LABELS}[self.mode]

    def counts(self) -> Dict[str, int]:
        result = {kind: 0 for kind in self.state_order}
        for char in self.ss:
            result[char] = result.get(char, 0) + 1
        return result

    def fractions(self) -> Dict[str, float]:
        total = float(len(self.ss)) or 1.0
        return {kind: count / total for kind, count in self.counts().items()}

    def region_list(self, kind: str) -> List[Region]:
        return [region for region in self.regions if region.kind == kind]

    @property
    def helix_fraction(self) -> float:
        return self.fractions()["H"]

    @property
    def sheet_fraction(self) -> float:
        return self.fractions()["E"]


def _clean_runs(chars: List[str], kind: str, min_length: int) -> None:
    index = 0
    total = len(chars)
    while index < total:
        if chars[index] != kind:
            index += 1
            continue
        end = index
        while end < total and chars[end] == kind:
            end += 1
        if end - index < min_length:
            for position in range(index, end):
                chars[position] = "C"
        index = end


def _regions_from_chars(chars: Sequence[str]) -> List[Region]:
    regions: List[Region] = []
    index = 0
    total = len(chars)
    while index < total:
        end = index
        while end < total and chars[end] == chars[index]:
            end += 1
        if chars[index] != "C":
            regions.append(Region(chars[index], index + 1, end))
        index = end
    return regions


@lru_cache(maxsize=8)
def _predictor(threads: int = 4, model_dir: Optional[str] = None, model: str = "lite"):
    return create_q8_predictor(model=model, model_dir=model_dir, threads=threads)


def _selected_states(prediction: Q8Prediction, states: int) -> str:
    if states == 8:
        return prediction.q8
    if states == 4:
        return prediction.q4
    if states == 3:
        return prediction.q3
    raise ValueError("states must be 8, 4, or 3")


def _postprocess(
    sequence: str,
    prediction: Q8Prediction,
    states: int,
    min_helix: int,
    min_sheet: int,
) -> SecondaryStructure:
    ss = _selected_states(prediction, states)
    chars = list(ss)
    for index, residue in enumerate(sequence.upper()):
        if residue == "P":
            chars[index] = "C"
    _clean_runs(chars, "H", min_helix)
    _clean_runs(chars, "E", min_sheet)
    ss = "".join(chars)
    return SecondaryStructure(
        sequence=sequence,
        ss=ss,
        regions=_regions_from_chars(chars),
        mode=states,
        probabilities=prediction.probabilities,
        confidence=prediction.confidence,
        raw_q8=prediction.raw_q8,
    )


def predict_secondary_structure(
    sequence: str,
    min_helix: int = 4,
    min_sheet: int = 3,
    min_turn: int = 3,
    engine: str = "q8",
    states: int = 8,
    threads: int = 4,
    model_dir: Optional[str] = None,
    model: str = "lite",
) -> SecondaryStructure:
    """预测单条序列，默认轻量 Q8；Large 可通过 model="large" 选择。"""
    del min_turn
    sequence = sequence.upper()
    if not sequence:
        return SecondaryStructure("", "", [], mode=states)
    if engine.lower() != "q8":
        raise ValueError("Only the Q8 engine is available in protstruct v1.0.0")
    prediction = _predictor(threads, model_dir, model).predict(sequence)
    return _postprocess(sequence, prediction, states, min_helix, min_sheet)


def predict_secondary_structure_batch(
    sequences: Sequence[str],
    min_helix: int = 4,
    min_sheet: int = 3,
    min_turn: int = 3,
    states: int = 8,
    threads: int = 4,
    model_dir: Optional[str] = None,
    model: str = "lite",
) -> List[SecondaryStructure]:
    """批量预测，模型只加载一次。"""
    del min_turn
    cleaned = [sequence.upper() for sequence in sequences]
    if any(not sequence for sequence in cleaned):
        raise ValueError("Q8 prediction requires non-empty sequences.")
    predictor = _predictor(threads, model_dir, model)
    predictions = [predictor.predict(sequence) for sequence in cleaned]
    return [
        _postprocess(sequence, prediction, states, min_helix, min_sheet)
        for sequence, prediction in zip(cleaned, predictions)
    ]


def ss_counts(ss: str) -> Dict[str, int]:
    result = {kind: 0 for kind in SS_ORDER}
    for char in ss:
        result[char] = result.get(char, 0) + 1
    return result
