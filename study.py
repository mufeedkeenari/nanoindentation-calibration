"""Run the cross-material study and export the measurements, fits and figure."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from calibration import DATA, ELASTIC, NAMES, compare, read_curves, reduced_modulus


def summarize(cases):
    rows = []
    for case in cases:
        model = case.main
        rows.append({
            "target": case.target,
            "reference_weights": dict(zip(model.references, model.weights.tolist())),
            "test_peak_mN": case.peak,
            "test_repeats": len(case.repeats),
            "force_interval_mN": [1, int(case.force[-1])],
            "rmse_nm": case.errors(),
            "single_calibration_peak_mN_to_paired_rmse_nm": case.single_peak_errors,
            "fitted_radius_um": model.radius_um,
            "fitted_compliance_nm_per_mN": model.compliance_nm_per_mN,
            "nominal_compliance_nm_per_mN": model.nominal_compliance_nm_per_mN,
        })
    errors = [r["rmse_nm"] for r in rows]
    return {
        "calibration_peaks_mN": [30, 40],
        "reduced_modulus_GPa": {m: reduced_modulus(m) for m in ELASTIC},
        "median_rmse_nm": {k: float(np.median([e[k] for e in errors])) for k in errors[0]},
        "paired_beats_both_constants": sum(e["paired"] < min(e["nominal"], e["constant"])
                                          for e in errors),
        "paired_within_repeat_scatter": sum(e["paired"] <= e["repeat"] for e in errors),
        "paired_beats_matched_peak": sum(e["paired"] < e["matched_peak_paired"] for e in errors),
        "comparisons": rows,
    }


def write_traces(cases, path):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["target", "test_peak_mN", "upper_mN", "force_mN",
                         "measured_median_nm", "p10_nm", "p90_nm", "nominal_nm",
                         "constant_nm", "paired_nm", "matched_peak_paired_nm"])
        for case in cases:
            lo, hi = np.percentile(case.repeats, [10, 90], axis=0)
            columns = (case.measured, lo, hi, case.main.nominal, case.main.constant,
                       case.main.paired, case.matched.paired)
            for force, *values in zip(case.force, *columns, strict=True):
                writer.writerow([case.target, case.peak, int(case.force[-1]), force,
                                 *(f"{x:.9f}" for x in values)])


def draw(cases, path):
    """Use identical axes across materials so the size of each error is visible."""
    ink, muted, teal, orange = "#142f45", "#496174", "#00776f", "#bd5628"
    band, rule = "#dce6ee", "#e2e9ed"
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.8), sharex=True, sharey="row")
    fig.subplots_adjust(left=.087, right=.975, top=.795, bottom=.14, hspace=.16, wspace=.14)
    fig.text(.025, .946, "Predicting a third material from two reference curves",
             color=ink, weight="bold", fontsize=18)
    fig.text(.025, .9, "Depth change from 1 mN in the 20 mN tests with sapphire probe VR23877",
             color=muted, fontsize=11)
    panel_cases = [c for c in cases if c.force[-1] == 15]
    for i, case in enumerate(panel_cases):
        top, bottom = axes[:, i]
        x, y = case.force, case.measured
        top.set_title(f"{NAMES[case.target]}   (n = {len(case.repeats)})", color=ink,
                      fontsize=12, weight="bold", pad=10)
        top.plot(x, case.main.paired, color=teal, lw=2.3)
        top.plot(x[::4], y[::4], "o", ms=4.7, mfc="white", mec=ink, mew=1.3)
        top.set_ylim(-6, 155)
        top.set_yticks([0, 50, 100, 150])
        lo, hi = np.percentile(case.repeats - y, [10, 90], axis=0)
        bottom.fill_between(x, lo, hi, color=band)
        bottom.axhline(0, color=muted, lw=.9)
        bottom.plot(x, case.main.constant - y, color=orange, lw=1.9, ls="--")
        bottom.plot(x, case.main.paired - y, color=teal, lw=2.3)
        bottom.set_ylim(-2.15, 3.5)
        bottom.set_yticks([-2, -1, 0, 1, 2, 3])
        bottom.set_xlabel("Force (mN)", color=ink, labelpad=5)
        for ax in (top, bottom):
            ax.set_xlim(.65, 15.35)
            ax.set_xticks([1, 5, 10, 15])
            ax.set_axisbelow(True)
            ax.grid(axis="y", color=rule, lw=.8)
            ax.tick_params(length=0, colors=muted, labelsize=10, pad=5)
            ax.spines[:].set_visible(False)
    axes[0, 0].set_ylabel("Depth change (nm)", color=ink, fontsize=11, labelpad=9)
    axes[1, 0].set_ylabel("Prediction − median (nm)", color=ink, fontsize=11, labelpad=9)
    legend = [
        Line2D([], [], ls="", marker="o", mfc="white", mec=ink, mew=1.3, label="Measured median"),
        Line2D([], [], lw=2.5, color=teal, label="Paired calibration"),
        Line2D([], [], lw=2, color=orange, ls="--", label="Fitted constant radius"),
        Patch(facecolor=band, label="10th–90th percentile of repeats"),
    ]
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(.5, .004),
               frameon=False, ncol=4, fontsize=10, labelcolor=ink, columnspacing=1.9)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--curves", type=Path, default=DATA / "curves.jsonl")
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    curves = read_curves(args.curves)
    cases = compare(curves)
    summary = summarize(cases)
    args.output.mkdir(exist_ok=True, parents=True)
    (args.output / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
    write_traces(cases, args.output / "traces.csv")
    draw(cases, args.output / "transfer.png")
    print(f"{sum(map(len, curves.values()))} indentations across {len(curves)} workbooks")
    print("All errors in nm. Peak and force window in mN.")
    print("Target          Peak  Window    Nominal  Constant  Paired  Repeat  Matched")
    for case in cases:
        e = case.errors()
        print(f"{NAMES[case.target]:16} {case.peak:2}    1-{case.force[-1]:<2.0f}     "
              f"{e['nominal']:6.3f}    {e['constant']:6.3f}  {e['paired']:6.3f}  "
              f"{e['repeat']:6.3f}   {e['matched_peak_paired']:6.3f}")
    print(f"Paired error within typical repeat scatter in "
          f"{summary['paired_within_repeat_scatter']}/{len(cases)} comparisons.")


if __name__ == "__main__":
    main()
