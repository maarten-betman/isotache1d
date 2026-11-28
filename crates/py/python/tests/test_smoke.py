"""Smoke tests of the Python bindings against the shipped example."""

import threading
import time
import tomllib
from pathlib import Path

import numpy as np
import pytest

import isotache_settlement as iso

EXAMPLE = Path(__file__).resolve().parents[4] / "examples" / "embankment.toml"


def example_dict() -> dict:
    with open(EXAMPLE, "rb") as f:
        return tomllib.load(f)


def test_run_from_path_reproduces_regression_numbers():
    res = iso.run(EXAMPLE)
    assert res.xs.shape == (13,) and res.times.shape == (4,)
    assert res.settlement.shape == (13, 4) and res.u_avg.shape == (13, 4)
    assert res.settlement.dtype == np.float64
    at_end = dict(zip(res.xs.tolist(), res.settlement[:, -1].tolist()))
    assert at_end[0.0] == pytest.approx(2.845, abs=1e-3)
    assert at_end[-10.0] == pytest.approx(2.087, abs=1e-3)
    assert at_end[10.0] == pytest.approx(2.232, abs=1e-3)
    assert "13 verticals" in repr(res)


def test_run_accepts_str_path_and_dict():
    from_path = iso.run(str(EXAMPLE))
    from_dict = iso.run(example_dict())
    np.testing.assert_allclose(from_dict.settlement, from_path.settlement, rtol=0, atol=1e-12)


def test_timeseries_and_profile():
    case = example_dict()
    case["output"] = {"xs": [0.0], "times": [365.0, 1000.0]}
    res = iso.run(case)
    series = res.timeseries(0)
    assert set(series) == {"t", "settlement", "u_avg", "u_max"}
    assert series["t"][0] == 0.0 and series["t"][-1] == 1000.0
    assert series["settlement"][-1] == pytest.approx(res.settlement[0, 1])
    assert np.all(np.diff(series["t"]) > 0)

    profile = res.profile(0, 1)
    assert set(profile) == {"z0", "depth", "u", "sig_eff", "eps", "eps_vp"}
    assert len(profile["z0"]) >= 100
    # the surface has come down by about the settlement
    assert profile["depth"][0] - profile["z0"][0] == pytest.approx(res.settlement[0, 1], rel=0.05)
    with pytest.raises(ValueError):
        res.profile(0, 5)
    with pytest.raises(ValueError):
        res.timeseries(3)


def test_column_matches_run():
    col = iso.column(EXAMPLE, x=0.0)
    assert col.x == 0.0
    assert col.t[-1] == 10_000.0
    assert col.t.shape == col.settlement.shape == col.u_avg.shape == col.u_max.shape
    assert col.settlement[-1] == pytest.approx(2.845, abs=1e-3)
    assert np.all(col.u_max >= col.u_avg - 1e-12)

    short = iso.column(EXAMPLE, 0.0, t_end=100.0)
    assert short.t[-1] == 100.0 and short.settlement[-1] < col.settlement[-1]


def test_errors():
    bad = example_dict()
    bad["soil"][0]["a"] = 0.5
    with pytest.raises(ValueError, match="0 < a < b"):
        iso.run(bad)
    typo = example_dict()
    typo["settings"]["dzz"] = 0.1
    with pytest.raises(ValueError, match="dzz"):
        iso.run(typo)
    with pytest.raises(OSError):
        iso.run("no-such-file.toml")
    with pytest.raises(ValueError, match="dict or the path"):
        iso.run(42)
    with pytest.raises(ValueError, match="unknown fit parameter"):
        iso.fit(EXAMPLE, [[0.0, 10.0, 0.1]] * 5, params=["kv"])


def test_fit_recovers_known_parameters(tmp_path):
    # readings from a case with the peat twice as permeable and POP + 5 kPa
    truth = example_dict()
    truth["soil"][0]["kv"] *= 2
    truth["soil"][0]["kh"] *= 2
    truth["soil"][0]["pop"] += 5.0
    times = [10.0, 30.0, 60.0, 120.0, 200.0, 400.0, 800.0]
    truth["output"] = {"xs": [0.0, 10.0], "times": times}
    res = iso.run(truth)
    plates = [[x, t, res.settlement[ix, it]] for ix, x in enumerate([0.0, 10.0]) for it, t in enumerate(times)]

    fit = iso.fit(EXAMPLE, plates, soils=["peat"])
    assert fit.converged
    values = {p["parameter"]: p["value"] for p in fit.parameters}
    assert values["k"] == pytest.approx(2.0, rel=0.02)
    assert values["pop"] == pytest.approx(5.0, rel=0.02)
    assert fit.rms < 1e-4 < fit.rms_start
    assert fit.correlation.shape == (2, 2)
    assert fit.computed.shape == (len(plates),)

    # the same readings as a NumPy array with weights, and as a CSV file
    table = np.column_stack([np.array(plates), np.ones(len(plates))])
    assert iso.fit(EXAMPLE, table, soils=["peat"]).rms < 1e-4
    csv = tmp_path / "plates.csv"
    csv.write_text("x_m,t_day,settlement_m\n" + "\n".join(",".join(map(repr, map(float, r))) for r in plates))
    assert iso.fit(EXAMPLE, csv, soils=["peat"]).rms < 1e-4


def test_gil_is_released_during_the_solve():
    case = example_dict()
    case["settings"]["dz"] = 0.02  # make the run long enough to observe
    case["output"]["xs"] = [0.0, 5.0]
    ticks = 0
    done = threading.Event()

    def ticker():
        nonlocal ticks
        while not done.is_set():
            ticks += 1
            time.sleep(0.001)

    thread = threading.Thread(target=ticker)
    thread.start()
    try:
        start = time.perf_counter()
        iso.run(case)
        elapsed = time.perf_counter() - start
    finally:
        done.set()
        thread.join()
    # with the GIL held the ticker could not run at all during the solve
    assert elapsed > 0.02 and ticks > 5, (elapsed, ticks)
