"""Transfer two reference loading curves to a third material with known elasticity."""

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# Young's modulus (GPa) and Poisson ratio. See the SpherIndent source in README.
ELASTIC = {"FS": (72.0, 0.17), "Si": (165.0, 0.27), "Al2O3": (403.0, 0.24)}
NAMES = {"FS": "Fused silica", "Si": "Silicon (100)", "Al2O3": "Sapphire (0001)"}
TIP = ELASTIC["Al2O3"]
NOMINAL_RADIUS_NM = 5000.0


def grid(upper):
    """Force in mN, including the 1 mN origin and the upper endpoint."""
    return np.arange(1.0, upper + 0.125, 0.25)


def reduced_modulus(material):
    e, nu = ELASTIC[material]
    tip_e, tip_nu = TIP
    return 1 / ((1 - nu**2) / e + (1 - tip_nu**2) / tip_e)


def read_curves(path=DATA / "curves.jsonl"):
    """Validate identifiers, repeat counts, coverage and the common origin."""
    sources = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
    counts = {(f["material"], f["peak_mN"]): f["tests"] for f in sources["files"]}
    groups = {key: {} for key in counts}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            key = row["material"], row["peak_mN"]
            test = row["test"]
            if key not in groups or test in groups[key]:
                raise ValueError(f"Unknown workbook or duplicate test {key} {test}")
            h = np.asarray(row["delta_h_nm"], dtype=float)
            expected = grid(5 if key[1] == 10 else 15)
            if h.shape != expected.shape or not np.isfinite(h).all() or h[0] != 0:
                raise ValueError(f"Invalid depth curve for {key} {test}")
            groups[key][test] = h
    if {key: len(tests) for key, tests in groups.items()} != counts:
        raise ValueError("Repeat counts differ from the NIST workbook inventory")
    return {key: np.stack(list(tests.values())) for key, tests in groups.items()}


@dataclass
class Prediction:
    references: tuple[str, str]
    weights: np.ndarray
    nominal: np.ndarray
    constant: np.ndarray
    paired: np.ndarray
    radius_um: float
    compliance_nm_per_mN: float
    nominal_compliance_nm_per_mN: float


def predict(force, references, target):
    """Fit only two reference medians. The target contributes its elastic constants."""
    if set(references) != set(ELASTIC) - {target} or len(references) != 2:
        raise ValueError("Supply the other two materials as references")
    h = np.stack(list(references.values()))
    if h.shape != (2, len(force)) or not np.isfinite(h).all():
        raise ValueError("Reference curves must cover the force grid")
    x = np.array([reduced_modulus(m) ** (-2 / 3) for m in references])
    xt = reduced_modulus(target) ** (-2 / 3)

    # Hertz displacement in nm for F in mN, E* in GPa and R in nm.
    # Subtracting at the origin removes a constant depth offset.
    df = force - force[0]
    g = (0.75e6) ** (2 / 3) * (force ** (2 / 3) - force[0] ** (2 / 3))
    contact = x[:, None] * g
    instrument = np.broadcast_to(df, h.shape)
    nominal_scale = NOMINAL_RADIUS_NM ** (-1 / 3)
    c0 = np.sum((h - nominal_scale * contact) * instrument) / np.sum(instrument**2)
    design = np.column_stack((contact.ravel(), instrument.ravel()))
    (scale, c), _, rank, _ = np.linalg.lstsq(design, h.ravel(), rcond=None)
    if rank != 2 or scale <= 0:
        raise ValueError("Cannot identify a positive constant radius")

    # At each force the two measurements determine a line in E*^(-2/3).
    # Evaluating it at xt is equivalent to solving for a slope and intercept.
    t = (xt - x[0]) / (x[1] - x[0])
    weights = np.array([1 - t, t])
    return Prediction(
        references=tuple(references), weights=weights,
        nominal=xt * g * nominal_scale + c0 * df,
        constant=xt * g * scale + c * df,
        paired=weights @ h,
        radius_um=float(scale**-3 / 1000),
        compliance_nm_per_mN=float(c),
        nominal_compliance_nm_per_mN=float(c0),
    )


def calibrate(curves, target, peaks, force):
    """Pool repeats within each reference, giving each indentation one vote."""
    references = {}
    for material in ELASTIC:
        if material == target:
            continue
        repeats = np.vstack([curves[material, p][:, :len(force)] for p in peaks])
        references[material] = np.median(repeats, axis=0)
    return predict(force, references, target)


def rmse(delta):
    return np.sqrt(np.mean(np.square(delta), axis=-1))


@dataclass
class Comparison:
    target: str
    peak: int
    force: np.ndarray
    repeats: np.ndarray
    main: Prediction
    matched: Prediction
    single_peak_errors: dict[int, float]

    @property
    def measured(self):
        return np.median(self.repeats, axis=0)

    def errors(self):
        center = self.measured
        return {
            "nominal": float(rmse(self.main.nominal - center)),
            "constant": float(rmse(self.main.constant - center)),
            "paired": float(rmse(self.main.paired - center)),
            "repeat": float(np.median(rmse(self.repeats - center))),
            "matched_peak_paired": float(rmse(self.matched.paired - center)),
        }


def compare(curves):
    """Keep each target fixed while changing the reference workbooks."""
    cases = []
    for target in ELASTIC:
        for peak, upper in ((10, 5), (20, 5), (20, 15)):
            force = grid(upper)
            main = calibrate(curves, target, (30, 40), force)
            matched = calibrate(curves, target, (peak,), force)
            repeats = curves[target, peak][:, :len(force)]
            center = np.median(repeats, axis=0)
            single = {
                p: float(rmse(calibrate(curves, target, (p,), force).paired - center))
                for p in (30, 40)
            }
            cases.append(Comparison(target, peak, force, repeats, main, matched, single))
    return cases
