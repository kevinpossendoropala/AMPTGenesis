#!/usr/bin/env python3
"""Run the physics checks of AMPT-Genesis (tests/physics/README.md).

    run_check.py --exe build/AMPT-Genesis.exe --work /tmp/ag-physics --all
    run_check.py --exe build/AMPT-Genesis.exe --work /tmp/ag-physics energy charges
    run_check.py --exe build/AMPT-Genesis.exe --work /tmp/ag-physics --all --capped   (coverage)

Every check runs AMPT-Genesis on the O+O event of tests/data/oo200_b2 (made with the
public AMPT, see its README) with the settings of checks.yaml, and compares the result
with something that does not come from AMPT-Genesis: the partons in AMPT's files, or the
output file read again. The numbers go to <work>/<check>/result.json, a Markdown report
to --report (default: standard output).

A check fails only if AMPT-Genesis fails, an output is missing or malformed, or a quantity
is outside a tolerance of tests/physics/tolerances.yaml. That file is empty: every
comparison is measured and shown, not judged.

--capped uses a coarser grid and judges nothing; the coverage build uses it.
"""

import argparse
import json
import math
import pathlib
import re
import shutil
import subprocess
import sys
import time

import numpy as np
import yaml

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent.parent
EVENT = REPO / "tests" / "data" / "oo200_b2"

# AMPT parton codes -> (baryon number, electric charge, strangeness), as for quarks in
# AMPTSmearer::fill_Tmunu; gluons (21) carry none.
QUARK_CHARGES = {
    1: (1 / 3, -1 / 3, 0),
    2: (1 / 3, 2 / 3, 0),
    3: (1 / 3, -1 / 3, -1),
    4: (1 / 3, 2 / 3, 0),
    5: (1 / 3, -1 / 3, 0),
    6: (1 / 3, 2 / 3, 0),
}


class CheckFailed(Exception):
    pass


# ---------------------------------------------------------------------------- running
def grid_settings(settings, capped):
    """The [npoints], [side_size] and [smearing] values of checks.yaml (full or capped)."""
    return dict(settings["grid_capped" if capped else "grid"])


def write_config(path, sections):
    path.write_text(
        "".join(
            f"[{s}]\n" + "".join(f"{k} = {v}\n" for k, v in keys.items())
            for s, keys in sections.items()
        )
    )


def run_genesis(exe, run_dir, grid, changes):
    """Run AMPT-Genesis on the stored event with `grid` and `changes` ({section: {key: value}})."""
    run_dir = run_dir.resolve()
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    sections = {
        "npoints": {"x": grid["nx"], "y": grid["ny"], "eta": grid["neta"]},
        "side_size": {"x": grid["Lx"], "y": grid["Ly"], "eta": grid["Leta"]},
        "smearing": {
            "sigma_r": grid["sigma_r"],
            "sigma_eta": grid["sigma_eta"],
            "K": grid["K"],
            "tau0": grid["tau0"],
        },
        "paths": {"input": str(EVENT), "output": str(run_dir / "ic.dat")},
        "coordinates": {"system": "hyperbolic"},
    }
    for section, keys in (changes or {}).items():
        sections.setdefault(section, {}).update(
            {k: str(v).lower() if isinstance(v, bool) else v for k, v in keys.items()}
        )
    write_config(run_dir / "genesis.cfg", sections)
    t0 = time.time()
    with open(run_dir / "genesis.log", "w") as log:
        rc = subprocess.run(
            [str(exe), "genesis.cfg"], cwd=run_dir, stdout=log, stderr=subprocess.STDOUT
        ).returncode
    if rc != 0:
        raise CheckFailed(f"AMPT-Genesis exited with {rc} (see {run_dir / 'genesis.log'})")
    return run_dir, time.time() - t0


def number_after(text, label):
    """The number that follows `label` in a log; CheckFailed if absent."""
    m = re.search(re.escape(label) + r"\s*([-+0-9.eE]+)", text)
    if not m:
        raise CheckFailed(f"'{label}' not found in the log")
    return float(m.group(1))


def read_output(path, columns):
    """Header (dx, dy, deta, xmin, ymin, etamin) and rows of an output file."""
    if not path.exists():
        raise CheckFailed(f"{path.name} was not written")
    lines = path.read_text().splitlines()
    head = lines[0].split()
    if head[0] != "#0" or len(head) != 8:
        raise CheckFailed(f"first line of {path.name} is not the grid header: {lines[0]!r}")
    dx, dy, deta, _, xmin, ymin, etamin = map(float, head[1:])
    rows = [line for line in lines if line and not line.startswith("#")]
    data = np.loadtxt(rows, ndmin=2) if rows else np.zeros((0, columns))
    if data.shape[1] != columns or not np.all(np.isfinite(data)):
        raise CheckFailed(f"{path.name}: expected {columns} finite columns, got shape {data.shape}")
    return {"dx": dx, "dy": dy, "deta": deta, "xmin": xmin, "ymin": ymin, "etamin": etamin}, data


# --------------------------------------------------------------------- the partons
def event_partons():
    """pid of every parton of parton-initial-afterPropagation.dat, and the header of ampt.dat."""
    lines = (EVENT / "parton-initial-afterPropagation.dat").read_text().splitlines()[1:]
    pids = [int(line.split()[0]) for line in lines if len(line.split()) >= 9]
    head = (EVENT / "ampt.dat").read_text().splitlines()[0].split()
    return pids, {"b": float(head[3]), "npart": int(head[4]) + int(head[5])}


def parton_charges(pids):
    """Net baryon number, electric charge and strangeness of a list of AMPT partons."""
    total = np.zeros(3)
    for pid in pids:
        if abs(pid) in QUARK_CHARGES:
            total += np.sign(pid) * np.array(QUARK_CHARGES[abs(pid)])
        elif pid != 21:
            raise CheckFailed(f"parton code {pid} is not a quark or a gluon")
    return dict(zip(("B", "Q", "S"), total))


# --------------------------------------------------------------------- the grid
def raw_integrals(header, data, tau0):
    """Energy and B, S, Q of a raw_tmunu output: the tau0-surface integrals of T^{tau mu} and j^tau."""
    eta, Ttt, Ttn = data[:, 2], data[:, 3], data[:, 6]
    cell = header["dx"] * header["dy"] * header["deta"] * tau0
    return {
        "E": float(np.sum(Ttt * np.cosh(eta) + tau0 * Ttn * np.sinh(eta)) * cell),
        "B": float(np.sum(data[:, 13]) * cell),
        "S": float(np.sum(data[:, 17]) * cell),
        "Q": float(np.sum(data[:, 21]) * cell),
    }


def eccentricity(x, y, w, n):
    """|<r^n e^{i n phi}>| / <r^n> with weight w, about the weighted centre."""
    x0, y0 = np.sum(w * x) / np.sum(w), np.sum(w * y) / np.sum(w)
    z = (x - x0) + 1j * (y - y0)
    r = np.abs(z)
    num = np.sum(w * r**n * np.exp(1j * n * np.angle(z)))
    return float(abs(num) / np.sum(w * r**n))


def written_eccentricities(path):
    """The eps_n values in the comment lines of an output file."""
    out = {}
    for line in path.read_text().splitlines():
        for label in ("eps_n_eta_integrated", "eps_n_midrapidity"):
            if line.startswith("# " + label):
                for n, v in re.findall(r"eps(\d)=([-+0-9.eE]+)", line):
                    out[f"{label}:eps{n}"] = float(v)
    return out


def table(rows, header):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for row in rows:
        out.append(
            "| " + " | ".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in row) + " |"
        )
    return "\n".join(out)


# --------------------------------------------------------------------- the checks
def check_energy(exe, work, spec, grid):
    """Energy on the grid against the energy of the partons kept on the tau0 surface."""
    result, rows = {}, []
    for name, changes in spec["runs"].items():
        run_dir, seconds = run_genesis(exe, work / name, grid, changes)
        log = (run_dir / "genesis.log").read_text()
        kept = number_after(log, "Energy on the tau0 surface:")
        total = float(re.search(r"Energy on the tau0 surface: \S+ of (\S+) GeV", log).group(1))
        raw = changes.get("output", {}).get("raw_tmunu", False)
        label = "Actual total energy (from raw T^{mu nu}):" if raw else "Actual total energy:"
        grid_energy = number_after(log, label) / grid["K"]
        r = {
            "initial_partons": total,
            "kept_partons": kept,
            "grid": grid_energy,
            "grid_over_kept": grid_energy / kept,
            "kept_over_initial": kept / total,
            "seconds": seconds,
        }
        if raw:  # the file holds the same tensor: read it again
            header, data = read_output(run_dir / "ic.dat", 25)
            r["file_over_log"] = (
                raw_integrals(header, data, grid["tau0"])["E"] / grid["K"] / grid_energy
            )
        result[name] = r
        rows.append(
            [name, total, kept, grid_energy, r["grid_over_kept"], r.get("file_over_log", "")]
        )
    text = table(
        rows, ["run", "E partons (GeV)", "E kept", "E grid / K", "grid / kept", "file / log"]
    )
    return result, text


def check_charges(exe, work, spec, grid):
    """B, S, Q on the grid against the charges of the partons (all kept: back-propagation)."""
    pids, head = event_partons()
    partons = parton_charges(pids)
    run_dir, seconds = run_genesis(exe, work / "raw", grid, spec["run"])
    header, data = read_output(run_dir / "ic.dat", 25)
    on_grid = raw_integrals(header, data, grid["tau0"])
    log = (run_dir / "genesis.log").read_text()
    kept = number_after(log, "Energy on the tau0 surface:")
    result = {
        "partons": partons,
        "npart": head["npart"],
        "grid": {k: on_grid[k] for k in ("B", "Q", "S")},
        "energy_grid_over_kept": on_grid["E"] / grid["K"] / kept,
        "seconds": seconds,
    }
    rows = [
        [k, partons[k], on_grid[k], on_grid[k] / partons[k] if partons[k] else ""]
        for k in ("B", "Q", "S")
    ]
    rows.append(["E / K (GeV)", kept, on_grid["E"] / grid["K"], on_grid["E"] / grid["K"] / kept])
    text = table(rows, ["quantity", "partons", "grid", "grid / partons"])
    text += f"\n\nNpart (ampt.dat) = {head['npart']}, net baryon number of the partons = {partons['B']:.6g}\n"
    return result, text


def check_deposit_center(exe, work, spec, grid):
    """The three eta_deposit_center settings: the same partons, so the same totals."""
    result, rows = {}, []
    for name, changes in spec["runs"].items():
        run_dir, seconds = run_genesis(exe, work / name, grid, changes)
        header, data = read_output(run_dir / "ic.dat", 25)
        result[name] = raw_integrals(header, data, grid["tau0"])
        result[name]["E"] /= grid["K"]
        result[name]["seconds"] = seconds
    ref = result[next(iter(result))]
    for name, r in result.items():
        rows.append(
            [name]
            + [r[k] for k in ("E", "B", "Q", "S")]
            + [r["E"] / ref["E"] - 1, r["B"] - ref["B"]]
        )
    text = table(rows, ["eta_deposit_center", "E / K", "B", "Q", "S", "E change", "B change"])
    return result, text


def check_eccentricities(exe, work, spec, grid):
    """eps_n written in the output header against eps_n recomputed from the written cells."""
    run_dir, seconds = run_genesis(exe, work / "standard", grid, spec.get("run", {}))
    header, data = read_output(run_dir / "ic.dat", 17)
    written = written_eccentricities(run_dir / "ic.dat")
    if len(written) != 8:
        raise CheckFailed(f"expected 8 eccentricities in the header, found {sorted(written)}")
    x, y, eta, e = data[:, 0], data[:, 1], data[:, 2], data[:, 3]
    mid = np.abs(eta) == np.min(np.abs(eta))
    result, rows = {}, []
    for n in range(2, 6):
        for label, sel in (("eps_n_eta_integrated", slice(None)), ("eps_n_midrapidity", mid)):
            key = f"{label}:eps{n}"
            again = eccentricity(x[sel], y[sel], e[sel], n)
            rel = abs(written[key] - again) / max(abs(again), 1e-300)
            result[key] = {"written": written[key], "recomputed": again, "relative": rel}
            rows.append([key, written[key], again, rel])
    result["seconds"] = seconds
    text = table(rows, ["quantity", "written", "recomputed", "relative difference"])
    return result, text


KINDS = {
    "energy": check_energy,
    "charges": check_charges,
    "deposit_center": check_deposit_center,
    "eccentricities": check_eccentricities,
}


def judge(name, result, tolerances):
    """Apply tests/physics/tolerances.yaml: <check>: {<quantity>: <largest allowed value>}."""
    failures = []
    for quantity, limit in (tolerances or {}).get(name, {}).items():
        value = result
        for part in quantity.split("."):
            value = value.get(part) if isinstance(value, dict) else None
        if value is None:
            failures.append(f"{quantity}: not measured")
        elif value > limit:
            failures.append(f"{quantity} = {value:.3g} > {limit}")
    return failures


def to_json(obj):
    if isinstance(obj, dict):
        return {k: to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_json(v) for v in obj]
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("checks", nargs="*")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--exe", required=True, help="the AMPT-Genesis.exe executable")
    parser.add_argument("--work", required=True, help="directory for the runs")
    parser.add_argument("--capped", action="store_true", help="coarser grid, nothing judged")
    parser.add_argument("--report", help="write the Markdown report here (appended)")
    args = parser.parse_args(argv)

    settings = yaml.safe_load((HERE / "checks.yaml").read_text())
    tolerances = yaml.safe_load((HERE / "tolerances.yaml").read_text()) or {}
    names = list(settings["checks"]) if args.all else args.checks
    unknown = [n for n in names if n not in settings["checks"]]
    if unknown or not names:
        parser.error(f"unknown or no checks: {unknown}; known: {list(settings['checks'])}")
    exe = pathlib.Path(args.exe).resolve()
    work = pathlib.Path(args.work).resolve()
    grid = grid_settings(settings, args.capped)
    commit = subprocess.run(
        ["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()

    report = [f"## AMPT-Genesis physics checks{' (capped)' if args.capped else ''}", ""]
    report += ["Grid: " + ", ".join(f"{k} = {v}" for k, v in grid.items()), ""]
    failed = []
    for name in names:
        spec = settings["checks"][name]
        t0 = time.time()
        try:
            result, text = KINDS[spec["kind"]](exe, work / name, spec, grid)
            problems = [] if args.capped else judge(name, result, tolerances)
            status = "failed: " + "; ".join(problems) if problems else "measured"
        except CheckFailed as e:
            result, text, status = {}, None, f"failed: {e}"
        if status.startswith("failed"):
            failed.append(name)
        (work / name).mkdir(parents=True, exist_ok=True)
        record = {
            "check": name,
            "status": status,
            "seconds": time.time() - t0,
            "commit": commit,
            "capped": args.capped,
            "grid": grid,
            "result": result,
        }
        (work / name / "result.json").write_text(json.dumps(to_json(record), indent=1))
        report += [f"### {name}: {status}", "", spec.get("about", ""), ""]
        if text:
            report += [text, ""]
        print(f"{name}: {status} ({time.time() - t0:.0f} s)", file=sys.stderr)

    text = "\n".join(report) + "\n"
    if args.report:
        with open(args.report, "a") as f:
            f.write(text)
    else:
        print(text)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
