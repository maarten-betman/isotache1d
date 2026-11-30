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


def test_undrained_shear_strength():
    case = example_dict()
    case["output"] = {"xs": [0.0], "times": [0.0, 1000.0]}
    plain = iso.run(case)
    case["soil"][0]["shansep"] = {"s": 0.3, "m": 0.8}
    res = iso.run(case)
    np.testing.assert_array_equal(res.settlement, plain.settlement)

    start, end = res.profile(0, 0), res.profile(0, 1)
    assert set(end) == {"z0", "depth", "u", "sig_eff", "eps", "eps_vp", "sig_yield", "su"}
    su, se, sy = end["su"], end["sig_eff"], end["sig_yield"]
    has = ~np.isnan(su)
    # the first soil has a strength, the soil below it has not
    assert has[0] and not has[-1] and 0 < has.sum() < len(su)
    np.testing.assert_allclose(su[has], 0.3 * se[has] ** 0.2 * sy[has] ** 0.8, rtol=1e-6)
    assert np.all(sy >= se)
    # under the embankment the strength has grown
    assert np.all(end["su"][has] > start["su"][has])

    case["settings"]["yield_stress"] = "isotache"
    aged = iso.run(case).profile(0, 1)
    assert np.all(aged["sig_yield"] >= sy) and np.any(aged["su"][has] > su[has])

    case["soil"][0]["shansep"] = {"s": 0.3, "m": 1.5}
    with pytest.raises(ValueError, match="shansep m"):
        iso.run(case)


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


def test_terzaghi_consolidation():
    # the dict has the keys of the TOML file: settings.consolidation, soil.cv, soil.ch
    case = example_dict()
    case["settings"]["consolidation"] = "terzaghi"
    for soil, cv in zip(case["soil"], [0.05, 0.004]):
        del soil["kv"], soil["kh"]
        soil["cv"] = cv
    case["soil"][0]["ch"] = 0.1
    res = iso.run(case)
    assert np.all(np.diff(res.settlement[6]) > 0) and res.settlement[6, -1] > 1.0
    assert res.u_avg[6, 0] > res.u_avg[6, -1] >= 0.0

    # twice the cv: the same pore pressure at half the time, without drains
    case["drains"]["x_min"], case["drains"]["x_max"] = 100.0, 101.0
    case["load"] = case["load"][:1]
    slow = iso.column(case, 0.0, t_end=400.0)
    for soil in case["soil"]:
        soil["cv"] *= 2
        soil.pop("ch", None)
    fast = iso.column(case, 0.0, t_end=200.0)
    assert slow.u_avg[-1] > 1.0 and slow.u_avg[-1] == pytest.approx(fast.u_avg[-1], rel=0.01)

    # each consolidation model rejects the keys of the other
    case["settings"]["consolidation"] = "darcy"
    with pytest.raises(ValueError, match="only used with Terzaghi"):
        iso.run(case)
    case = example_dict()
    case["settings"]["consolidation"] = "terzaghi"
    with pytest.raises(ValueError, match="cv is required"):
        iso.run(case)


def test_darcy_from_cv():
    case = example_dict()
    with pytest.raises(ValueError, match="Terzaghi consolidation"):
        iso.darcy_from_cv(case)
    case["settings"]["consolidation"] = "terzaghi"
    for soil, cv in zip(case["soil"], [0.05, 0.004]):
        del soil["kv"], soil["kh"]
        soil["cv"] = cv
    case["soil"][0]["ch"] = 0.1
    rows = iso.darcy_from_cv(case, x=0.0)
    assert [r["soil"] for r in rows] == [s["name"] for s in case["soil"]]
    peat = rows[0]
    assert peat["kh"] == pytest.approx(2 * peat["kv"])
    assert peat["ck"] == pytest.approx(case["soil"][0]["b"] * np.log(10))
    assert peat["kv_top"] > peat["kv"] > peat["kv_base"] > 0
    # the formula of the D-Settlement manual (17.8) with the stresses that are returned
    b, a = case["soil"][0]["b"], case["soil"][0]["a"]
    kv = b * 9.81 * 0.05 / peat["sigp"] * (peat["sigp"] / peat["sig_eff"]) ** (a / b)
    assert peat["kv"] == pytest.approx(kv, rel=0.05)  # mean of two cells against the mean stress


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
    assert fit.no_effect == [False] * len(fit.parameters)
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


def small_case() -> dict:
    case = example_dict()
    case["settings"]["dz"] = 0.5
    case["output"] = {"xs": [0.0, 10.0], "times": [365.0, 10_000.0]}
    return case


def test_monte_carlo():
    case = small_case()
    mc = iso.monte_carlo(case, realisations=40, seed=3)
    assert mc.realisations == 40 and mc.clamped == 0
    assert mc.p5.shape == mc.p50.shape == mc.p95.shape == (2, 2)
    assert np.all(mc.p5 < mc.p50) and np.all(mc.p50 < mc.p95)
    np.testing.assert_array_equal(mc.xs, [0.0, 10.0])
    np.testing.assert_array_equal(mc.times, [365.0, 10_000.0])
    # the band brackets the deterministic result
    det = iso.run(case).settlement
    assert np.all(mc.p5 < det) and np.all(det < mc.p95)
    # the example file asks for the residual settlement between 365 and 10000 days
    assert mc.residual_p50.shape == (2,)
    assert np.all(mc.residual_p5 < mc.residual_p50) and np.all(mc.residual_p50 < mc.residual_p95)
    assert "40 realisations" in repr(mc)

    # the same seed reproduces, another seed does not
    np.testing.assert_array_equal(iso.monte_carlo(case, realisations=40, seed=3).p50, mc.p50)
    assert not np.array_equal(iso.monte_carlo(case, realisations=40, seed=4).p50, mc.p50)


def test_monte_carlo_options_and_errors():
    case = small_case()
    del case["monte_carlo"]
    plain = iso.monte_carlo(case, realisations=10)
    assert plain.residual_p50 is None
    with_residual = iso.monte_carlo(case, realisations=10, residual=(365.0, 5000.0))
    assert with_residual.residual_p50.shape == (2,)

    # without variation every realisation is the deterministic run
    for soil in case["soil"]:
        soil["variation"] = {}
    fixed = iso.monte_carlo(case, realisations=5)
    np.testing.assert_array_equal(fixed.p5, fixed.p95)
    np.testing.assert_array_equal(fixed.p50, iso.run(case).settlement)

    for soil in case["soil"]:
        del soil["variation"]
    with pytest.raises(ValueError, match="no soil has a variation"):
        iso.monte_carlo(case)
    with pytest.raises(ValueError, match="at least one realisation"):
        iso.monte_carlo(small_case(), realisations=0)
    with pytest.raises(ValueError, match="t1 < t2"):
        iso.monte_carlo(small_case(), residual=(500.0, 100.0))


def test_state_and_load_steps():
    case = example_dict()
    case["output"] = {"xs": [-10.0, 0.0], "times": [365.0]}
    res = iso.run(case)
    state = res.state(0)
    n = sum(len(res.profile(ix, 0)["z0"]) for ix in range(2))
    assert all(len(v) == n for v in state.values())
    assert set(state["soil"]) == {"peat", "clay"}
    assert state["layer"].dtype == np.int64 and set(state["layer"]) == {0, 1}
    np.testing.assert_allclose(state["sig_eff"], state["sig_tot"] - state["u_hydro"] - state["u"], atol=1e-9)
    np.testing.assert_array_equal(state["y"], state["surface"] - state["depth"])
    assert state["load"][0] == pytest.approx(40.0) and state["load"][-1] == 90.0
    assert np.isnan(state["su"]).all()

    np.testing.assert_array_equal(res.load_step_times, [0.0, 90.0])
    before = res.load_step_state(1)
    after = res.load_step_state(1, after=True)
    assert before["t"][0] == 90.0 and 90.0 < after["t"][0] <= 90.01
    assert before["load"][-1] == 54.0 and after["load"][-1] == 90.0
    # under the crest the top cell gets all of the second load at once
    top = np.flatnonzero(before["x"] == 0.0)[0]
    assert after["sig_tot"][top] - before["sig_tot"][top] == pytest.approx(36.0, abs=1e-3)
    with pytest.raises(ValueError, match="no load step 2"):
        res.load_step_state(2)
    with pytest.raises(ValueError, match="no output time 1"):
        res.state(1)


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


def test_a_case_with_a_level_runs_from_a_dict_and_from_a_file():
    """examples/levels.toml: the fill thickness is fitted when the case is read, either way."""
    path = EXAMPLE.with_name("levels.toml")
    with open(path, "rb") as f:
        case = tomllib.load(f)
    res = iso.run(case)
    centre = list(res.xs).index(0.0)
    # 3.5 m above ground level after a year takes far more than 3.5 m of fill: the ground settles over 2 m
    assert np.interp(365.0, res.timeseries(centre)["t"], res.timeseries(centre)["settlement"]) > 2.0
    np.testing.assert_allclose(iso.run(path).settlement, res.settlement)


def test_loads_returns_the_fitted_loads():
    """`loads`: plain loads as they are; a load with `level` as the loads the fit found, which give the same run."""
    with open(EXAMPLE, "rb") as f:
        plain = tomllib.load(f)
    got = iso.loads(plain)
    assert [ld["time"] for ld in got] == [ld["time"] for ld in plain["load"]]
    assert got[0]["points"] == plain["load"][0]["points"] and got[0]["fill"] is None and got[0]["t_end"] is None

    with open(EXAMPLE.with_name("levels.toml"), "rb") as f:
        case = tomllib.load(f)
    fitted = iso.loads(case)
    assert len(fitted) == 2 and fitted[0]["fill"] == {"gamma_unsat": 18.0, "gamma_sat": 20.0}
    # the crest is graded down; the load goes to zero just outside the two ends of its level
    graded = fitted[1]["points"]
    assert all(q < 0.0 for _, q in graded[1:-1]) and graded[0][1] == 0.0 and graded[-1][1] == 0.0
    assert abs(graded[0][0] + 5.001) < 1e-9 and abs(graded[-1][0] - 5.001) < 1e-9
    res = iso.run(case)
    case["load"] = [{k: v for k, v in ld.items() if v is not None} for ld in fitted]
    np.testing.assert_allclose(iso.run(case).settlement, res.settlement, atol=1e-9)
