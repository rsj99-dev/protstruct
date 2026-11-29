# -*- coding: utf-8 -*-
"""DSSP 传统八态标签解析，仅用于离线训练和评测。"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Tuple

from .alphabet import AA_ALPHABET, Q8_LABELS


@dataclass
class DsspResidue:
    chain: str
    residue_number: int
    insertion_code: str
    aa: str
    label: str


def normalize_dssp_label(raw: str) -> str:
    label = raw.strip().upper()
    if not label or label == "-":
        return "C"
    if label not in Q8_LABELS:
        raise ValueError("Unsupported DSSP label: %r" % raw)
    return label


def parse_dssp_text(text: str, strict: bool = True) -> List[DsspResidue]:
    """解析 DSSP legacy 固定宽度格式。

    DSSP 4 可能输出 PPII 等额外注释；这些标签不属于传统 Q8。strict=True 时直接报错，
    strict=False 时跳过相关残基并保留其前后的链断裂信息。
    """
    residues: List[DsspResidue] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if len(line) < 17 or not line[:5].strip().isdigit():
            continue
        try:
            serial = int(line[:5])
            residue_number = int(line[5:10])
        except ValueError:
            continue
        del serial
        chain = line[11].strip() or "_"
        insertion_code = line[10].strip()
        aa = line[13].upper()
        if aa not in AA_ALPHABET:
            # MSE 等在 DSSP 中通常已经写作 M；其余非标准残基不参与训练。
            continue
        try:
            label = normalize_dssp_label(line[16])
        except ValueError as exc:
            if strict:
                raise ValueError("DSSP line %d: %s" % (line_number, exc)) from exc
            continue
        residues.append(DsspResidue(chain, residue_number, insertion_code, aa, label))
    if not residues:
        raise ValueError("No valid DSSP residues found")
    return residues


def continuous_segments(residues: Iterable[DsspResidue], min_length: int = 1) -> List[List[DsspResidue]]:
    """按链和残基编号连续性切分，缺失坐标不会被标成 C。"""
    segments: List[List[DsspResidue]] = []
    current: List[DsspResidue] = []
    for residue in residues:
        if current:
            previous = current[-1]
            continuous = (
                residue.chain == previous.chain
                and residue.insertion_code == previous.insertion_code
                and residue.residue_number == previous.residue_number + 1
            )
            if not continuous:
                if len(current) >= min_length:
                    segments.append(current)
                current = []
        current.append(residue)
    if len(current) >= min_length:
        segments.append(current)
    return segments


def select_chain_segment(text: str, chain: str, min_length: int = 30, max_length: int = 1000) -> Tuple[str, str]:
    residues = [residue for residue in parse_dssp_text(text, strict=False) if residue.chain == chain]
    if not residues:
        raise ValueError("DSSP chain %r not found" % chain)
    segments = continuous_segments(residues, min_length=min_length)
    segments = [segment for segment in segments if len(segment) <= max_length]
    if not segments:
        raise ValueError("No continuous chain segment in the requested length range")
    segment = max(segments, key=len)
    return "".join(residue.aa for residue in segment), "".join(residue.label for residue in segment)


def parse_legacy_dssp(text: str) -> Dict[str, Tuple[str, str]]:
    """返回每个链的最长连续片段，供数据审计和测试使用。"""
    residues = parse_dssp_text(text, strict=False)
    output: Dict[str, Tuple[str, str]] = {}
    for chain in sorted({residue.chain for residue in residues}):
        chain_residues = [residue for residue in residues if residue.chain == chain]
        segments = continuous_segments(chain_residues, min_length=1)
        segment = max(segments, key=len)
        output[chain] = ("".join(residue.aa for residue in segment), "".join(residue.label for residue in segment))
    return output
