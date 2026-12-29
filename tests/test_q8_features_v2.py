# -*- coding: utf-8 -*-
import json
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import numpy as np
    import lightgbm as lgb
except ImportError:  # pragma: no cover - optional legacy feature test
    raise unittest.SkipTest("FeatureV2 tests require the optional legacy-lightgbm dependencies")

SOFTWARE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOFTWARE))

from protstruct.q8.features import FeatureExtractor  # noqa: E402
from protstruct.q8.features_v2 import (  # noqa: E402
    DEFAULT_CONFIG_V2, FullWindowBlock, MultiscaleFeatureExtractor,
)
from protstruct.q8.predictor import Q8Predictor  # noqa: E402


class FeatureV2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = json.loads(DEFAULT_CONFIG_V2.read_text(encoding="utf-8"))
        cls.base_config = json.loads((SOFTWARE / "protstruct" / "q8" / "feature_config.json").read_text(encoding="utf-8"))

    def test_default_matches_751_baseline_exactly(self):
        old = FeatureExtractor(radius=10, config=self.base_config)
        new = MultiscaleFeatureExtractor(groups=[], windows=[], config=self.config, base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        for sequence in ("ACDEFGHIKLMNPQRSTVWY", "M" * 60, "ACDX" * 20, "G" * 7):
            self.assertTrue(np.array_equal(old.transform_sequence(sequence), new.transform_sequence(sequence)))
        self.assertEqual(new.n_features, 751)

    def test_full_window_blocks_match_legacy(self):
        for window in (5, 9, 15, 31):
            block = FullWindowBlock(window, self.base_config)
            old = FeatureExtractor(window_size=window, config=self.base_config)
            for sequence in ("ACD", "ACDEFGHIKLMNPQRSTVWY" * 3, "X" * 17):
                np.testing.assert_allclose(block.transform(sequence), old.transform_sequence(sequence), rtol=0, atol=1e-7)
            self.assertEqual(len(block.feature_names()), block.n_features)

    def test_all_groups_dimension_and_names(self):
        extractor = MultiscaleFeatureExtractor(
            groups=["multiscale", "physchem", "blosum62", "patterns"],
            windows=[5, 9, 15, 31], config=self.config,
            base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json",
        )
        self.assertEqual(extractor.n_features, 3436)
        self.assertEqual(len(extractor.feature_names()), extractor.n_features)
        output = extractor.transform_sequence("ACDEFGHIKLMNPQRSTVWY" * 2)
        self.assertEqual(output.shape, (40, 3436))
        self.assertEqual(output.dtype, np.float32)
        self.assertTrue(np.isfinite(output).all())

    def test_padding_empty_and_batch_boundaries(self):
        extractor = MultiscaleFeatureExtractor(groups=["multiscale", "patterns"], windows=[5, 31],
                                               config=self.config, base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        self.assertEqual(extractor.transform_sequence("").shape, (0, extractor.n_features))
        first = extractor.transform_sequence("ACD")
        second = extractor.transform_sequence("WYX")
        batch = extractor.transform_many(["ACD", "WYX"])
        np.testing.assert_array_equal(batch, np.concatenate([first, second]))

    def test_blosum62_encoding_and_unknown_zero(self):
        extractor = MultiscaleFeatureExtractor(groups=["blosum62"], config=self.config,
                                               base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        output = extractor.transform_sequence("AX")
        order = self.config["blosum62"]["order"]
        self.assertEqual(output[0, 751 + 10 * 20 + order.index("A")], 4.0)
        self.assertEqual(float(np.sum(output[1, 751 + 10 * 20:751 + 11 * 20])), 0.0)
        matrix = np.asarray(self.config["blosum62"]["matrix"])
        np.testing.assert_array_equal(matrix, matrix.T)

    def test_entropy_and_gly_pro_density(self):
        extractor = MultiscaleFeatureExtractor(groups=["patterns"], config=self.config,
                                               base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        names = extractor.feature_names()
        homogeneous = extractor.transform_sequence("A" * 40)[20]
        self.assertAlmostEqual(float(homogeneous[names.index("entropy_5")]), 0.0)
        mixed = extractor.transform_sequence("ACDEFGHIKLMNPQRSTVWY")[10]
        self.assertAlmostEqual(float(mixed[names.index("entropy_31")]), math.log2(20), places=5)
        gly = extractor.transform_sequence("G" * 20)[10]
        self.assertAlmostEqual(float(gly[names.index("gly_density_3")]), 1.0)
        self.assertAlmostEqual(float(gly[names.index("pro_density_3")]), 0.0)

    def test_selected_feature_indices(self):
        full = MultiscaleFeatureExtractor(groups=["patterns"], config=self.config,
                                          base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        selected = MultiscaleFeatureExtractor(groups=["patterns"], config=self.config,
                                              base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json",
                                              selected_indices=[0, 751, 766])
        output = selected.transform_sequence("ACDEFGHIKLMNPQRSTVWY")
        self.assertEqual(output.shape, (20, 3))
        np.testing.assert_array_equal(output, full.transform_sequence("ACDEFGHIKLMNPQRSTVWY")[:, [0, 751, 766]])
        self.assertEqual(selected.feature_names(), [full.feature_names()[index] for index in [0, 751, 766]])
        with self.assertRaises(ValueError):
            MultiscaleFeatureExtractor(groups=["patterns"], config=self.config, selected_indices=[0, 0])

    def test_fourier_amplitude_distinguishes_periodic_pattern(self):
        extractor = MultiscaleFeatureExtractor(groups=["patterns"], config=self.config,
                                               base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        names = extractor.feature_names()
        index = names.index("hydropathy_fourier_31_2.3")
        constant = extractor.transform_sequence("A" * 40)[20, index]
        alternating = extractor.transform_sequence("IL" * 20)[20, index]
        self.assertGreater(float(alternating), float(constant))

    def test_v2_model_metadata_round_trip(self):
        extractor = MultiscaleFeatureExtractor(groups=["patterns"], config=self.config,
                                               base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        rng = np.random.default_rng(42)
        train_x = rng.normal(size=(80, extractor.n_features)).astype(np.float32)
        train_y = np.tile(np.arange(8, dtype=np.int32), 10)
        booster = lgb.train({"objective": "multiclass", "num_class": 8, "num_leaves": 4,
                             "verbose": -1, "num_threads": 1}, lgb.Dataset(train_x, label=train_y), num_boost_round=2)
        with tempfile.TemporaryDirectory() as temporary:
            model_dir = Path(temporary)
            (model_dir / "model.txt").write_text(booster.model_to_string(), encoding="utf-8")
            shutil.copyfile(DEFAULT_CONFIG_V2, model_dir / "feature_config.json")
            shutil.copyfile(SOFTWARE / "protstruct" / "q8" / "feature_config.json", model_dir / "base_feature_config.json")
            metadata = {"label_order": list("HGIEBTSC"), "label_scheme": "DSSP-8",
                        "prediction_mode": "sequence_only_cpu", "model_type": "lightgbm",
                        "transition_strength": 0.0, **extractor.metadata()}
            (model_dir / "metadata.json").write_text(json.dumps(metadata), encoding="utf-8")
            predictor = Q8Predictor(model_dir=str(model_dir), threads=1)
            prediction = predictor.predict("ACDEFGHIKLMNPQRSTVWY")
            self.assertEqual(len(prediction.q8), 20)
            self.assertEqual(predictor.extractor.metadata()["feature_names"], extractor.feature_names())

    def test_metadata_is_deterministic(self):
        extractor = MultiscaleFeatureExtractor(groups=["physchem"], config=self.config,
                                               base_config_path=SOFTWARE / "protstruct" / "q8" / "feature_config.json")
        first = extractor.metadata()
        second = extractor.metadata()
        self.assertEqual(first, second)
        self.assertEqual(first["feature_schema_version"], "2.0")
        self.assertEqual(first["n_features"], 836)
        self.assertEqual(len(first["feature_config_sha256"]), 64)


if __name__ == "__main__":
    unittest.main()
