"""The helpers of tests/physics/run_check.py on inputs with known answers."""

import math
import pathlib
import sys

import numpy as np
import pytest
import yaml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "physics"))
import run_check  # noqa: E402

PHYSICS = pathlib.Path(run_check.__file__).parent


def test_checks_file():
    settings = yaml.safe_load((PHYSICS / "checks.yaml").read_text())
    assert settings["checks"], "no checks"
    for name, spec in settings["checks"].items():
        assert spec["kind"] in run_check.KINDS, name
        assert spec.get("about"), name
    for grid in ("grid", "grid_capped"):
        g = settings[grid]
        # sigma / spacing a whole number: the longitudinal kernel then sums to one
        ratio = g["sigma_eta"] / (g["Leta"] / (g["neta"] - 1))
        assert ratio == pytest.approx(round(ratio)), grid
    assert (yaml.safe_load((PHYSICS / "tolerances.yaml").read_text()) or {}) == {}


def test_the_stored_event_is_complete():
    pids, head = run_check.event_partons()
    assert len(pids) == 595
    assert head == {"b": 2.0, "npart": 23}
    for name in ("input.ampt", "seed", "parton-collisionsHistory.dat"):
        assert (run_check.EVENT / name).exists(), name


def test_parton_charges():
    # a proton's valence quarks, an anti-strange and a gluon
    c = run_check.parton_charges([2, 2, 1, -3, 21])
    assert c["B"] == pytest.approx(2 / 3)
    assert c["Q"] == pytest.approx(1 + 1 / 3)
    assert c["S"] == pytest.approx(1)
    with pytest.raises(run_check.CheckFailed):
        run_check.parton_charges([2101])


def test_raw_integrals():
    # two cells at eta = 0 and eta = 1 of a 0.5 x 0.5 x 0.25 grid, tau0 = 0.4
    header = {"dx": 0.5, "dy": 0.5, "deta": 0.25, "xmin": 0, "ymin": 0, "etamin": 0}
    data = np.zeros((2, 25))
    data[:, 2] = [0.0, 1.0]
    data[:, 3] = [2.0, 3.0]  # T^{tau tau}
    data[:, 6] = [0.0, 1.0]  # T^{tau eta}
    data[:, 13] = [1.0, -1.0]  # j_B^tau
    data[:, 21] = [0.5, 0.5]  # j_Q^tau
    r = run_check.raw_integrals(header, data, 0.4)
    cell = 0.5 * 0.5 * 0.25 * 0.4
    assert r["E"] == pytest.approx((2.0 + 3.0 * math.cosh(1) + 0.4 * math.sinh(1)) * cell)
    assert r["B"] == pytest.approx(0.0)
    assert r["Q"] == pytest.approx(1.0 * cell)
    assert r["S"] == 0.0


def test_eccentricity_of_an_elliptic_gaussian():
    sx, sy = 2.0, 1.0
    x, y = np.meshgrid(np.linspace(-14, 14, 561), np.linspace(-14, 14, 561))
    w = np.exp(-((x - 0.3) ** 2) / (2 * sx**2) - y**2 / (2 * sy**2))
    eps2 = run_check.eccentricity(x.ravel(), y.ravel(), w.ravel(), 2)
    assert eps2 == pytest.approx((sx**2 - sy**2) / (sx**2 + sy**2), rel=1e-6)
    assert run_check.eccentricity(x.ravel(), y.ravel(), w.ravel(), 3) == pytest.approx(
        0.0, abs=1e-9
    )


def test_written_eccentricities(tmp_path):
    f = tmp_path / "ic.dat"
    f.write_text(
        "#0 1 1 1 0 -1 -1 -1\n# eps_n_eta_integrated eps2=0.25 eps3=0.5 eps4=1e-05 eps5=0\n"
        "# eps_n_midrapidity eps2=0.3 eps3=0.1 eps4=0.2 eps5=0.4\n"
    )
    e = run_check.written_eccentricities(f)
    assert len(e) == 8
    assert e["eps_n_eta_integrated:eps4"] == 1e-05
    assert e["eps_n_midrapidity:eps5"] == 0.4


def test_read_output(tmp_path):
    f = tmp_path / "ic.dat"
    f.write_text("#0 0.2 0.2 0.2 0 -6 -6 -8\n# comment\n" + " ".join(["1"] * 17) + "\n")
    header, data = run_check.read_output(f, 17)
    assert header["etamin"] == -8 and data.shape == (1, 17)
    with pytest.raises(run_check.CheckFailed):
        run_check.read_output(f, 25)
    with pytest.raises(run_check.CheckFailed):
        run_check.read_output(tmp_path / "missing.dat", 17)
    (tmp_path / "bad.dat").write_text("x y z\n")
    with pytest.raises(run_check.CheckFailed):
        run_check.read_output(tmp_path / "bad.dat", 17)


def test_number_after():
    log = "Energy on the tau0 surface: 2257.37 of 2295.5 GeV\nActual total energy: 12 (/K = 6)\n"
    assert run_check.number_after(log, "Energy on the tau0 surface:") == 2257.37
    assert run_check.number_after(log, "Actual total energy:") == 12
    with pytest.raises(run_check.CheckFailed):
        run_check.number_after(log, "missing:")


def test_write_config(tmp_path):
    run_check.write_config(tmp_path / "c.cfg", {"npoints": {"x": 3}, "smearing": {"K": 1.5}})
    assert (tmp_path / "c.cfg").read_text() == "[npoints]\nx = 3\n[smearing]\nK = 1.5\n"


def test_judge():
    assert run_check.judge("x", {"q": 2.0}, {}) == []
    assert run_check.judge("x", {"q": 2.0}, {"x": {"q": 3.0}}) == []
    assert run_check.judge("x", {"q": 2.0}, {"x": {"q": 1.0}}) != []
    assert run_check.judge("x", {"a": {"q": 2.0}}, {"x": {"a.q": 1.0}}) != []
    assert run_check.judge("x", {}, {"x": {"q": 1.0}}) != []


def test_to_json():
    assert run_check.to_json({"a": np.float64(1.5), "b": [np.int64(2), math.inf]}) == {
        "a": 1.5,
        "b": [2, None],
    }
