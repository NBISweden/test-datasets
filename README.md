# spatialmsi test data

Test data for the `nf-core/spatialmsi` pipeline (Mass Spectrometry Imaging).

## Contents

Eight small imzML/ibd pairs, subsampled from real MALDI-FTICR MSI acquisitions
(SolariX, three matrices: FMP10, FMP10-2, DHB, NEDC), two sections per matrix (four for FMP10)
so cross-section steps (m/z harmonisation, inter-normalisation, outlier
detection) are exercised, not just single-section processing.

| File stem            | Matrix  | Polarity | Pixel size | Grid  | Peaks/pixel |
| --------------------- | ------- | -------- | ---------- | ----- | ----------- |
| `FMP10_01_30_30`       | FMP10   | positive | 150 µm     | 30×30 | 800         |
| `FMP10_02_30_30`       | FMP10   | positive | 150 µm     | 30×30 | 800         |
| `FMP10-2_01_30_30`     | FMP10-2 | positive | 150 µm     | 30×30 | 800         |
| `FMP10-2_02_30_30`     | FMP10-2 | positive | 150 µm     | 30×30 | 800         |
| `DHB_01_30_30`         | DHB     | positive | 150 µm     | 30×30 | 800         |
| `DHB_02_30_30`         | DHB     | positive | 150 µm     | 30×30 | 800         |
| `NEDC_01_30_30`        | NEDC    | negative | 150 µm     | 30×30 | 800         |
| `NEDC_02_30_30`        | NEDC    | negative | 150 µm     | 30×30 | 800         |

Each `.imzML` carries all acquisition metadata the pipeline auto-detects:
processed/centroid mode, FTICR instrument CV term, 150 µm pixel size, and the
correct polarity for its matrix. Each `.ibd` is 8,640,016 bytes
(900 pixels × 800 peaks × 12 bytes + 16-byte UUID header) — real peak data
(sorted m/z, finite intensities), not synthetic.

`testdata/subsample_imzml.py` is the generator script used to produce these files from
the full-size source acquisitions (~500–590 MB `.ibd` each), included here so
the dataset is reproducible and so new subsamples can be produced the same way
in future.

## How these were generated

Source files were the full-resolution 150 µm imzML/ibd pairs (e.g. `20260320_SpatialMultiomics_FMP10_150um_s01.imzML`).

Each output file was produced with a **spatial crop + peak thinning**:

```bash
python testdata/subsample_imzml.py \
    --input  <source>.imzML \
    --output <matrix>_<section>_30_30.imzML \
    --center-crop 30 30 \
    --top-k-peaks 800 \
    --polarity <positive|negative>   # see table above; matches config/samples.csv
```

- `--center-crop 30 30` keeps a 900-pixel window centred on the acquisition —
  a real spatial crop (not a random pixel subset), so tissue masking and
  section labelling still have real structure to work with.
- `--top-k-peaks 800` keeps the 800 most intense peaks per pixel. FTICR data is
  extremely peak-dense (~8,000–9,000 peaks/pixel in the source), so the file
  size is dominated by peaks-per-pixel, not pixel count — cropping alone
  cannot shrink a 500+ MB `.ibd` to a usable test size without also thinning
  the spectra. Peaks kept are real (highest-intensity), not synthetic.
- `--polarity` **must be set explicitly per matrix.** The Rule 0b source files
  did not carry a polarity CV term, so the tool stamps one in. Positive:
  FMP10, FMP10-2, DHB. Negative: NEDC. **Do not derive this order by hand** —
  a manual per-file loop previously swapped the DHB/NEDC polarities; verify
  against `config/samples.csv` in the main pipeline repo before regenerating.

To regenerate or produce a new crop:

```bash
python testdata/subsample_imzml.py --input <source>.imzML --output <name>.imzML \
    --center-crop 30 30 --top-k-peaks 800 --polarity positive
```

Run `python testdata/subsample_imzml.py --help` for all options (`--bbox` for a precise
region in original coordinates, `--stride` for a coarse whole-image
downsample, `--mz-range` to restrict to an m/z window).

## Verifying a file

```python
from pyimzml.ImzMLParser import ImzMLParser
p = ImzMLParser("testdata/FMP10_01_30_30.imzML")
print(len(p.coordinates))          # 900
mz, intens = p.getspectrum(0)
print(len(mz))                     # 800
```

## Source

Derived from real MALDI-FTICR MSI acquisitions (SolariX, Uppsala University
Spatial MS Unit), subsampled for CI/test use per the
[nf-core test data guidelines](https://nf-co.re/docs/contributing/test_data_guidelines)
(as small as possible, as large as necessary). Not biologically meaningful at
this size/crop — for pipeline structural/integration testing only.
