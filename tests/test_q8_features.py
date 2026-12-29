# -*- coding: utf-8 -*-
import unittest

try:
    import numpy as np
except ImportError:  # pragma: no cover - optional legacy feature test
    raise unittest.SkipTest("FeatureExtractor tests require the optional numpy dependency")

from protstruct.q8.alphabet import AA_TO_INDEX, PAD_INDEX, normalize_sequence
from protstruct.q8.features import FeatureExtractor


class Q8FeatureTests(unittest.TestCase):
    def test_standard_and_unknown_residues(self):
        self.assertEqual(len(AA_TO_INDEX), 22)
        self.assertEqual(normalize_sequence("acd-BZJ"), "ACDXXXX")
        self.assertEqual(AA_TO_INDEX["-"], PAD_INDEX)

    def test_default_shape_and_finite(self):
        extractor = FeatureExtractor(radius=8)
        features = extractor.transform_sequence("ACDEFGHIKLMNPQRSTVWY")
        self.assertEqual(features.shape, (20, 611))
        self.assertTrue(np.isfinite(features).all())
        self.assertEqual(len(extractor.feature_names()), 611)

    def test_padding_at_termini(self):
        extractor = FeatureExtractor(radius=2, include_properties=False, include_stats=False)
        features = extractor.transform_sequence("AC")
        self.assertEqual(features.shape[1], 5 * 22)
        self.assertEqual(features[0, PAD_INDEX], 1.0)
        self.assertEqual(features[1, 4 * 22 + PAD_INDEX], 1.0)

    def test_batch_consistency(self):
        extractor = FeatureExtractor(radius=4)
        first = extractor.transform_sequence("ACDEFG")
        second = extractor.transform_many(["ACD", "EFG"])
        combined = extractor.transform_sequence("ACDEFG")
        self.assertTrue(np.array_equal(first, combined))
        self.assertEqual(second.shape[0], 6)

    def test_radius_changes_feature_count(self):
        self.assertNotEqual(FeatureExtractor(radius=4).n_features, FeatureExtractor(radius=10).n_features)


if __name__ == "__main__":
    unittest.main()
