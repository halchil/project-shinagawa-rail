"""数理モジュールの単体検証: 既知の解・保存則・境界条件。実データを必要としない。"""
import numpy as np
import pytest

from shinagawa_rail import config
from shinagawa_rail.analysis import network
from shinagawa_rail.models import food, heat, population
from shinagawa_rail.models import input_output as io
from shinagawa_rail.models import materials as mat


def test_leontief_known_2x2():
    # 手計算: (I-A)^{-1} = 1/0.62 [[0.8,0.3],[0.2,... ]] ; A=[[.1,.3],[.2,.2]], det=.9*.8-.06=.66
    A = np.array([[0.1, 0.3], [0.2, 0.2]])
    x = io.total_output(A, [10, 20])
    assert np.allclose(x, [(0.8 * 10 + 0.3 * 20) / 0.66, (0.2 * 10 + 0.9 * 20) / 0.66])
    assert np.allclose(x, A @ x + [10, 20])


def test_leontief_neumann_series():
    A = np.random.default_rng(0).random((8, 8)) * 0.1
    s, t = np.eye(8), np.eye(8)
    for _ in range(300):
        t = t @ A
        s = s + t
    assert np.allclose(io.leontief_inverse(A), s)


def test_unproductive_is_rejected():
    A = np.array([[0.6, 0.6], [0.6, 0.6]])
    assert not io.is_productive(A)
    with pytest.raises(ValueError):
        io.total_output(A, [1, 1])


def test_equipment_can_break_reproduction():
    """経常投入では生産可能でも、設備更新を含めると再生産不能になりうる。"""
    A = np.array([[0.3, 0.2], [0.2, 0.3]])
    assert io.is_productive(A)
    R = io.reproduction_matrix(A, np.array([8.0, 8.0]), 0.1, np.array([1.0, 0.0]))
    assert not io.is_productive(R)


def test_material_mass_conservation_and_nonnegative():
    r = mat.simulate(100, 30, 15, 0.8, 500)
    assert np.allclose(r.in_use + r.reserve + r.dissipated, 130)
    for a in (r.in_use, r.reserve, r.dissipated):
        assert (a >= -1e-12).all()


@pytest.mark.parametrize("rho", [0.0, 0.5, 0.9])
def test_depletion_matches_analytic(rho):
    U, life, S = 100.0, 20.0, 50.0
    T = mat.depletion_time(S, U / life, rho)
    r = mat.simulate(U, S, life, rho, int(T) + 50)
    assert np.nonzero(r.satisfied < 1 - 1e-9)[0][0] == pytest.approx(T, abs=1)


def test_perfect_recycling_boundary():
    assert mat.depletion_time(1, 1, 1.0) == np.inf
    with pytest.raises(ValueError):
        mat.depletion_time(1, 1, 1.1)


def test_rock_limited_by_scarcest():
    r, e = mat.rock_requirement({"fe": 100, "cu": 8}, 0.5)
    assert e == "cu" and r == pytest.approx(8 / (28e-6 * 0.5))


def test_heat_chords_are_safe_and_tight():
    a = (1.0, 3.0, 800.0, 3.0)
    s, c = heat.chords(*a)
    A = np.geomspace(0.01, 5000, 500)
    approx, exact = (s[:, None] * A + c[:, None]).min(0), heat.capacity_gw(A, *a)
    assert (approx <= exact * (1 + 1e-12)).all() and (approx / exact).min() > 0.985


def test_heat_blackbody_reference():
    assert 4 * heat.SIGMA_SB * 288**3 == pytest.approx(5.42, abs=0.01)   # W/m2/K, 仮定範囲の上限の根拠


def test_heat_density_falls_with_size():
    q = [heat.capacity_gw(A, 1, 3, 800, 3) / A for A in (1, 100, 10000)]
    assert q[0] > q[1] > q[2] > 3


def test_vertical_farm_energy_conservation():
    p = config.parameters()
    v = food.vertical_farm(p)
    food_kw = p["food_supply"] * 4184 / 86400 / 1e3
    assert food_kw == pytest.approx(0.1283, abs=1e-3)       # 2650 kcal/日 = 128 W
    assert v["power_kw"] > food_kw / p["vf_led"]            # 総合効率は1を超えない
    assert v["canopy_m2"] * p["vf_par"] * p["vf_photosynthesis"] / 1e3 == pytest.approx(food_kw)


def test_population_replacement_is_stationary():
    s = population.survival()
    n0 = population.stable_ages(s) * 10
    N = population.project(n0, population.replacement_tfr(s), 300, s).sum(1)
    assert N[-1] == pytest.approx(10, rel=1e-6)
    assert population.project(n0, 1.15, 100, s).sum(1)[-1] < 6


def test_cascade_known_graph():
    # 0→1→2, 3 は独立。0の停止は1,2へ伝播する
    A = np.zeros((4, 4))
    A[0, 1] = A[1, 2] = 0.2
    assert network.cascade(A, 0.1, np.array([0, 1, 1, 1.0])).tolist() == [0, 0, 0, 1]
    assert network.cascade(A, 0.3, np.array([0, 1, 1, 1.0])).tolist() == [0, 1, 1, 1]


def test_parameter_table_is_complete():
    for k, v in config.parameter_table().items():
        assert v["low"] <= v["value"] <= v["high"], k
        assert v["ev"] in "ABCD" and 0 <= v["level"] <= 6 and v["unit"] and v["dist"] in ("uniform", "loguniform"), k
        if v["dist"] == "loguniform":
            assert v["low"] > 0
    with pytest.raises(KeyError):
        config.parameters(no_such=1)
