# -*- coding: utf-8 -*-
import unittest

from protstruct.q8.alphabet import Q8_LABELS, q8_to_q3
from protstruct.q8.labels import normalize_dssp_label, parse_dssp_text


class Q8LabelTests(unittest.TestCase):
    def test_all_eight_labels(self):
        self.assertEqual(tuple("HGIEBTSC"), Q8_LABELS)
        for label in Q8_LABELS:
            self.assertEqual(normalize_dssp_label(label), label)

    def test_blank_and_dash_map_to_coil(self):
        self.assertEqual(normalize_dssp_label(""), "C")
        self.assertEqual(normalize_dssp_label(" - "), "C")

    def test_invalid_label_raises(self):
        with self.assertRaises(ValueError):
            normalize_dssp_label("P")

    def test_q8_to_q3(self):
        self.assertEqual(q8_to_q3("HGIEBTSC"), "HHHEECCC")

    def test_parse_fixed_width_dssp(self):
        line = list(" " * 17)
        line[0:5] = "    1"
        line[5:10] = "    1"
        line[10] = " "
        line[11] = "A"
        line[13] = "G"
        line[16] = "H"
        residues = parse_dssp_text("".join(line))
        self.assertEqual(len(residues), 1)
        self.assertEqual((residues[0].aa, residues[0].label), ("G", "H"))


if __name__ == "__main__":
    unittest.main()
