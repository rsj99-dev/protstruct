# Bundled data

The default Tiny-TCN Q8 model is located at:

```text
protstruct/models/q8_tiny_tcn/
```

It contains `model.bin`, `metadata.json`, and `transition_matrix.json`. The optional large model lives in `protstruct/models/q8_large_msresbigru/` (`model.onnx`, `metadata.json`, `transition_matrix.json`). The historical LightGBM model is not bundled in v1.0.0; external legacy model directories can still be loaded with the `legacy-lightgbm` extra.
