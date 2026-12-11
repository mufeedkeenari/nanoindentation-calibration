"""Rebuild the small loading-curve dataset from NIST's original workbooks."""

import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import unquote, urlparse
from urllib.request import Request, urlopen

import numpy as np
from openpyxl import load_workbook

from calibration import DATA, grid

HEADINGS = ("Segment", "Displacement Into Surface", "Load On Sample", "Time On Sample")
UNITS = (None, "nm", "mN", "s")


def verified_file(folder, item, offline=False):
    """Never parse or overwrite a local workbook with an unexpected digest."""
    name = Path(unquote(urlparse(item["url"]).path)).name
    path = folder / name
    if path.is_file():
        payload = path.read_bytes()
    elif offline:
        raise FileNotFoundError(f"Missing NIST workbook {path}")
    else:
        print(f"Fetching {name}", flush=True)
        request = Request(item["url"], headers={"User-Agent": "nanoindentation-calibration/1.0"})
        with urlopen(request, timeout=60) as response:
            payload = response.read(item["bytes"] + 1)
    if len(payload) != item["bytes"] or hashlib.sha256(payload).hexdigest() != item["sha256"]:
        raise ValueError(f"Size or SHA-256 mismatch for {name}. Check the NIST release.")
    if not path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
    return path


def loading_branch(rows, force):
    """Extract one loading segment and subtract the depth at the first grid point."""
    rows = iter(rows)
    if next(rows, None) != HEADINGS or next(rows, None) != UNITS:
        raise ValueError("Unexpected column names or units")
    samples = []
    for label, depth, load, _ in rows:
        if not samples and label != "Load Segment Type":
            continue
        if samples and label:
            break
        samples.append((load, depth))
    if len(samples) < 2:
        raise ValueError("Missing or incomplete loading segment")
    x, y = np.asarray(samples, dtype=float).T
    if not np.isfinite([x, y]).all():
        raise ValueError("Missing or nonfinite measurements")
    # A few readings near zero repeat or reverse in force. Average ties.
    loads, groups = np.unique(x, return_inverse=True)
    depths = np.bincount(groups, weights=y) / np.bincount(groups)
    if loads[0] > force[0] or loads[-1] < force[-1]:
        raise ValueError("Loading segment does not span the requested grid")
    on_grid = np.interp(force, loads, depths)
    return on_grid - on_grid[0]


def extract(path, item):
    peak = item["peak_mN"]
    force = grid(5 if peak == 10 else 15)
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        if len(workbook.worksheets) != item["tests"]:
            raise ValueError(f"Unexpected number of tests in {path.name}")
        for sheet in workbook:
            try:
                values = loading_branch(sheet.values, force)
            except ValueError as error:
                raise ValueError(f"{path.name}, {sheet.title} — {error}") from error
            yield {"material": item["material"], "peak_mN": peak, "test": sheet.title,
                   "delta_h_nm": np.round(values, 9).tolist()}
    finally:
        workbook.close()


def rebuild(folder, offline=False):
    sources = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
    rows = []
    for item in sources["files"]:
        path = verified_file(folder, item, offline)
        rows.extend(extract(path, item))
    return "".join(json.dumps(row, allow_nan=False) + "\n" for row in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("raw"), help="NIST workbook cache")
    parser.add_argument("--offline", action="store_true", help="Use only local workbooks")
    parser.add_argument("--output", type=Path, default=Path("output/curves.jsonl"))
    args = parser.parse_args()
    curves = rebuild(args.raw, args.offline)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(curves, encoding="utf-8", newline="\n")
    print(f"Wrote {len(curves.splitlines())} curves to {args.output}")
    reference = DATA / "curves.jsonl"
    if reference.exists() and args.output.resolve() != reference.resolve():
        if curves != reference.read_text(encoding="utf-8"):
            raise SystemExit("Rebuilt curves differ from the included dataset.")
        print("Rebuilt curves match the included dataset.")


if __name__ == "__main__":
    main()
