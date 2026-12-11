# How well does a nanoindentation calibration transfer between materials?

I wanted to know how much confidence to put in a calibration when the probe moves to a different material. I used [NIST's spherical indentation measurements](https://doi.org/10.18434/mds2-4051) on fused silica, silicon and sapphire. Each time, I set aside one material, calibrated on the other two and predicted how much farther the probe would move as the force increased from 1 mN. I supplied the elastic constants of all three materials.

**Silicon was the easiest to predict.** Over 1–5 mN the paired calibration missed the median silicon curve by 0.092–0.212 nm RMS, less than the typical variation between repeats. The corresponding errors were 0.404–0.447 nm for sapphire and 1.793–2.759 nm for fused silica.

![Measured and predicted loading curves for three materials above their signed errors. The fused silica prediction overshoots by 2.71 nm near 5.5 mN.](results/transfer.png)

The top row makes all three predictions look equally good. The lower row shows what that scale hides. At 5.5 mN, the paired model predicts **2.71 nm too much** displacement for fused silica. By 15 mN, it predicts **0.56 nm too little**. Checking the endpoint alone would miss most of the error.

## How well did the calibration transfer?

I used 224 indentations from 12 workbooks for one sapphire probe with a nominal radius of 5 µm. The calibration pools the 30 and 40 mN tests on each reference material. The separate 10 and 20 mN tests on the third material provide the comparison. These peak loads identify the experiments. Each model uses only the part of the loading curve inside the stated force window.

- **Nominal** fixes the radius at 5 µm and fits one constant instrument compliance. Some fits give an unphysical negative compliance, a sign of model mismatch.
- **Fitted** estimates a single radius and compliance together.
- **Paired** uses the two reference depths at each force to predict the third.
- **Repeat** measures how far an individual indentation typically lies from the median curve.

Each error is a root mean square difference in **nanometres**. Lower is better. Repeat is the median of the individual repeat errors.

| Material left out | Peak (mN) | Window (mN) | Nominal | Fitted | Paired | Repeat |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fused silica | 10 | 1–5 | 4.392 | 3.401 | 2.759 | 0.399 |
| Fused silica | 20 | 1–5 | 3.472 | 2.488 | 1.793 | 0.383 |
| Fused silica | 20 | 1–15 | 4.230 | 2.658 | 1.449 | 0.391 |
| Silicon (100) | 10 | 1–5 | 0.746 | 0.666 | **0.212** | 0.559 |
| Silicon (100) | 20 | 1–5 | 0.617 | 0.591 | **0.092** | 0.225 |
| Silicon (100) | 20 | 1–15 | 0.647 | 0.933 | 0.372 | 0.267 |
| Sapphire (0001) | 10 | 1–5 | 1.331 | 0.519 | 0.404 | 0.302 |
| Sapphire (0001) | 20 | 1–5 | 1.316 | 0.678 | 0.447 | 0.233 |
| Sapphire (0001) | 20 | 1–15 | 2.120 | 0.986 | 0.421 | 0.304 |

The paired method beat both constant models in all nine comparisons. **Only the two bold estimates fell within typical repeat variation.** The 20 mN rows reuse measurements in overlapping windows, so the nine rows are dependent. The repeat column describes the scatter of individual curves. A confidence interval for the median would answer a different question.

## Why the reference pair matters

Silicon lies between fused silica and sapphire in the Hertz contact model. Its predicted depth change is a weighted average of the two reference curves, about **34% fused silica and 66% sapphire**. Predicting fused silica requires extrapolation. The model multiplies the silicon curve by 2.95 and subtracts 1.95 times the sapphire curve. Small differences between those curves can grow substantially in the prediction.

I also tried matching the peak load of the reference and test experiments. The median paired error across the nine comparisons rose from **0.421 to 1.213 nm**. That switch also changes which repeats enter the calibration. The [calculation notes](METHODS.md) show what happens when I use just one reference workbook per material.

This is a check on depth predictions from one probe. It cannot establish the elastic modulus of an unknown sample or separate a changing contact radius from instrument displacement.

## Run the study

From the repository root, use Python 3.12 in a virtual environment. The [processed loading curves](data/curves.jsonl) are included, so the analysis runs offline once the dependencies are installed.

```sh
python -m pip install -r requirements.txt
python study.py
python -m unittest -v
```

Open `output/transfer.png` or compare your results with the saved [per-force predictions](results/traces.csv) and [errors, weights and fitted parameters](results/summary.json).

To rebuild the curves from the original measurements, run the following commands. The first downloads about 3.7 MB, checks all 12 file sizes and SHA-256 digests against the [source inventory](data/sources.json), and compares the rebuilt curves with the included copy.

```sh
python prepare.py
python study.py --curves output/curves.jsonl --output output/rebuilt
```

If the original workbooks are already together in a folder, use `python prepare.py --raw path/to/workbooks --offline`.

## Sources and reuse

- Y. B. Gerbig and N. A. Alderete (2025). [SpherIndent demonstration measurements](https://doi.org/10.18434/mds2-4051), NIST, version 1.0.1. I used datasets D, E and F for probe VR23877. NIST collected and curated the measurements. I extracted the loading curves, designed the cross-material comparisons and generated the figure and tables. [Data terms and changes](data/NIST-NOTICE.md).
- N. A. Alderete and Y. B. Gerbig (2026). [SpherIndent](https://doi.org/10.1016/j.softx.2026.102894), *SoftwareX* **35**, 102894. I used the [reference elastic properties](https://github.com/usnistgov/SpherIndent/blob/48098ff0a7e0da76dadf4e9a2bc882f0c9e072c4/SourceCode/SpherIndent.py#L183-L196) from NIST's software. This independent Python implementation uses no SpherIndent code or precomputed calibration output.
- W. Li, H. Bei, J. Qu and Y. Gao (2013). [Effects of machine stiffness on the loading–displacement curve during spherical nano-indentation](https://doi.org/10.1557/jmr.2013.164), *Journal of Materials Research* **28**, 1903–1911. Two-reference displacement method.
- D. Avadanii, A. Kareer, L. Hansen and A. Wilkinson (2023). [Calibration and data-analysis routines for nanoindentation with spherical tips](https://doi.org/10.1557/s43578-023-01041-6), *Journal of Materials Research* **38**, 4042–4056. Reference selection and load-dependent calibration.

The original code and documentation are available under the [PolyForm Noncommercial License 1.0.0](LICENSE). NIST retains its own [terms for the data](https://www.nist.gov/open/license).
