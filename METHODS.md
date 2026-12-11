# From a loading curve to a prediction

## One point by hand

At 5 mN the calibration curves give median depth changes of 56.091 nm on fused silica and 26.844 nm on sapphire. Combining them with the silicon weights gives

$$
0.339075 \times 56.091 + 0.660925 \times 26.844 \simeq 36.761 \ \mathrm{nm}.
$$

The median measured on silicon in the 20 mN tests was 36.750 nm. The difference at this one force is about 0.01 nm. The 0.092 nm in the [results table](README.md#how-well-did-the-calibration-transfer) includes all 17 force points from 1 to 5 mN.

## Measurements and split

NIST's [demonstration data](https://doi.org/10.18434/mds2-4051) include several probes. Here the same sapphire sphere, VR23877, contacts all three specimens. The table counts the individual tests available after NIST's outlier exclusions.

| Specimen | Code | 10 mN | 20 mN | 30 mN | 40 mN |
| --- | --- | ---: | ---: | ---: | ---: |
| Fused silica | FS | 19 | 16 | 19 | 20 |
| Si (100) | Si | 18 | 18 | 19 | 20 |
| Sapphire (0001) | Al2O3 | 18 | 20 | 17 | 20 |

[prepare.py](prepare.py) checks each source file against the NIST record. It reads the loading segment of each worksheet, ending before the hold. It checks the units, sorts by force, averages depths at identical forces and interpolates linearly within the measured force range. Subtracting the interpolated depth at 1 mN removes a constant displacement offset. Thermal drift, errors in the contact force origin and departures from elasticity may remain.

[Each JSON line](data/curves.jsonl) identifies one workbook by specimen and peak load, then one indentation by worksheet name. The `delta_h_nm` array starts at 1 mN, in steps of 0.25 mN. It ends at 5 mN for the 10 mN tests and 15 mN for the other tests. Nine decimal places preserve the numerical calculation through export. They imply no corresponding instrument resolution.

For each target I pool the 30 and 40 mN repeats separately for each of the two other materials. The pointwise median gives one curve per reference. The 10 and 20 mN target workbooks remain separate. I use the target's tabulated elastic properties to make the prediction and its measured curves only to calculate errors.

## Contact mechanics

The [SpherIndent defaults](https://github.com/usnistgov/SpherIndent/blob/48098ff0a7e0da76dadf4e9a2bc882f0c9e072c4/SourceCode/SpherIndent.py#L183-L196) give Young's modulus $E$ and Poisson ratio $\nu$. The reduced modulus includes deformation of both the sphere and specimen.

$$
\frac{1}{E^*} = \frac{1-\nu^2}{E} + \frac{1-\nu_\mathrm{tip}^2}{E_\mathrm{tip}}
$$

| Material | E (GPa) | Poisson ratio | E* with sapphire tip (GPa) |
| --- | ---: | ---: | ---: |
| Fused silica | 72 | 0.17 | 63.19 |
| Silicon | 165 | 0.27 | 125.67 |
| Sapphire, also used for the probe | 403 | 0.24 | 213.82 |

With force $F$ in mN, radius $R$ in nm and compliance $C$ in nm/mN, the Hertz model plus frame displacement gives the change in depth in nm from $F_0 = 1$ mN. Define $x = (E^*)^{-2/3}$, using the numerical value of the reduced modulus in GPa.

$$
\Delta h(F) =
x \left(\frac{3 \times 10^6}{4}\right)^{2/3}
\left(F^{2/3}-F_0^{2/3}\right) R^{-1/3} + C(F-F_0).
$$

The nominal model fixes $R = 5000$ nm. The fitted model estimates $R^{-1/3}$ and $C$ jointly. Both use ordinary least squares over the two reference curves in each force window. The nominal model sometimes needs a negative coefficient for $C$ to compensate for the fixed radius. Those fits indicate model mismatch and have no physical interpretation as a negative frame compliance.

## A separate calibration at each force

Following the two-reference idea of [Li et al.](https://doi.org/10.1557/jmr.2013.164), allow the contact coefficient and the shared displacement to vary with force. At any given force the relation is a line in $x$. For references 1 and 2 and a target $t$,

$$
w = \frac{x_t-x_1}{x_2-x_1}, \qquad
\widehat{\Delta h_t} = (1-w)\Delta h_1 + w\Delta h_2.
$$

The weights depend only on the assumed elastic properties. The reference depths change at every force. Two points always determine a line, so agreement with those two curves cannot validate the model. The third curve supplies that check. Only silicon lies between the references. For fused silica and sapphire the model extrapolates in $x$ while staying inside the measured force range.

This calculation predicts displacement directly. It does not identify separate functions for physical tip radius and machine compliance. The scalar elastic constants approximate the single-crystal responses. See [Avadanii et al.](https://doi.org/10.1557/s43578-023-01041-6) for a fuller treatment of load-dependent spherical calibration.

## Error and sensitivity to the selected experiments

For each test workbook I take the median displacement at each force. I compute the root mean square error (RMSE) of the prediction relative to this curve, with equal weight for every grid point including the shared origin. For repeat variation I compute the same RMSE for each individual indentation against the median and take the median of those errors. The figure instead shades the pointwise 10th to 90th percentiles about the median. Neither quantity estimates uncertainty in the median.

I held the target records fixed and repeated the paired calculation with different calibration workbooks. The last three rows each use one workbook per reference.

| Calibration tests for each reference | Median RMSE across nine comparisons (nm) |
| --- | ---: |
| 30 and 40 mN pooled, main analysis | 0.421 |
| Same peak as target, 10 or 20 mN | 1.213 |
| 30 mN only | 0.629 |
| 40 mN only | 0.397 |

At the same peak load as the target, the error was larger in all nine comparisons than with the pooled references. Even the 30 mN workbook alone gave smaller errors than matching the peak in all nine cases. Changing workbooks changes the individual indentations, their count and potentially the loading history. These observations alone cannot identify a cause or establish an optimal peak load.

[Full numerical results](results/summary.json) include the two single-peak checks under `single_calibration_peak_mN_to_paired_rmse_nm`. [The traces](results/traces.csv) report depth changes for all three main models, the matched-peak calculation and the measured distribution.
