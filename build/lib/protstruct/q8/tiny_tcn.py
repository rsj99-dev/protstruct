# -*- coding: utf-8 -*-
"""纯 Python 标准库 Tiny-TCN 推理回退。"""

from __future__ import annotations

import math
import struct
import sys
from array import array
from pathlib import Path
from typing import List, Sequence

MAGIC = b"PSTCN01\0"
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"


class TinyTCN:
    def __init__(self, model_path: Path) -> None:
        self.blocks = []
        with model_path.open("rb") as handle:
            if handle.read(8) != MAGIC:
                raise ValueError("Invalid Tiny-TCN model magic")
            n_blocks, self.input_channels, self.hidden_channels, self.classes = struct.unpack("<IIII", handle.read(16))
            if (n_blocks, self.input_channels, self.hidden_channels, self.classes) != (3, 20, 64, 8):
                raise ValueError("Unsupported Tiny-TCN model dimensions")
            for block_index in range(n_blocks):
                in_channels = self.input_channels if block_index == 0 else self.hidden_channels
                block = {
                    "conv_weight": self._read_floats(handle, self.hidden_channels * in_channels * 5),
                    "conv_bias": self._read_floats(handle, self.hidden_channels),
                    "skip_weight": None, "skip_bias": None,
                }
                if block_index == 0:
                    block["skip_weight"] = self._read_floats(handle, self.hidden_channels * self.input_channels)
                    block["skip_bias"] = self._read_floats(handle, self.hidden_channels)
                self.blocks.append(block)
            self.head_weight = self._read_floats(handle, self.classes * self.hidden_channels)
            self.head_bias = self._read_floats(handle, self.classes)

    @staticmethod
    def _read_floats(handle, count: int) -> array:
        data = handle.read(count * 4)
        if len(data) != count * 4:
            raise ValueError("Truncated Tiny-TCN model weights")
        values = array("f")
        values.frombytes(data)
        if sys.byteorder != "little":
            values.byteswap()
        return values

    @staticmethod
    def _conv1d(inputs: Sequence[Sequence[float]], weight: Sequence[float], bias: Sequence[float],
                out_channels: int, in_channels: int, kernel: int, dilation: int) -> List[List[float]]:
        length = len(inputs[0]) if inputs else 0
        padding = dilation * (kernel // 2)
        output = [[0.0] * length for _ in range(out_channels)]
        for out_channel in range(out_channels):
            base = out_channel * in_channels * kernel
            out = output[out_channel]
            for position in range(length):
                value = bias[out_channel]
                for in_channel in range(in_channels):
                    channel = inputs[in_channel]
                    weight_base = base + in_channel * kernel
                    for kernel_index in range(kernel):
                        source = position - padding + kernel_index * dilation
                        if 0 <= source < length:
                            value += channel[source] * weight[weight_base + kernel_index]
                out[position] = value
        return output

    def predict(self, sequence: str) -> List[List[float]]:
        sequence = sequence.upper()
        length = len(sequence)
        x = [[0.0] * length for _ in range(self.input_channels)]
        for position, residue in enumerate(sequence):
            index = AA_ORDER.find(residue)
            if index >= 0:
                x[index][position] = 1.0
        for block_index, block in enumerate(self.blocks):
            convolved = self._conv1d(x, block["conv_weight"], block["conv_bias"],
                                     self.hidden_channels, len(x), 5, 1 << block_index)
            if block["skip_weight"] is None:
                skip = x
            else:
                skip = self._conv1d(x, block["skip_weight"], block["skip_bias"],
                                    self.hidden_channels, len(x), 1, 1)
            x = [[max(0.0, convolved[channel][position] + skip[channel][position])
                  for position in range(length)] for channel in range(self.hidden_channels)]
        logits = self._conv1d(x, self.head_weight, self.head_bias, self.classes, self.hidden_channels, 1, 1)
        probabilities = []
        for position in range(length):
            row = [logits[channel][position] for channel in range(self.classes)]
            maximum = max(row)
            exponentials = [math.exp(value - maximum) for value in row]
            total = sum(exponentials)
            probabilities.append([value / total for value in exponentials])
        return probabilities
