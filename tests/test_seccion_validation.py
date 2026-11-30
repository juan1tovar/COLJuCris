import numpy as np
import pytest

import public_data
import Seccion
import curvas
import design_col


def _axial_test_section():
    section = Seccion.seccion(21, 0.4, 0.25)
    bar = Seccion.seccion_varilla("#3", 420, 200000)
    section.refXY = np.array([[-0.05, 0], [0.05, 0]])
    section.varillas = [bar, bar]
    return section


@pytest.mark.parametrize("fc", [0, -1, np.nan, np.inf, None, "21", True])
def test_concrete_strength_must_be_finite_and_positive(fc):
    with pytest.raises(ValueError):
        Seccion.concreto(fc)


@pytest.mark.parametrize(
    "dimensions",
    [
        (0.0, 0.2),
        (-0.1, 0.2),
        (np.nan, 0.2),
        (0.2, np.inf),
        (None, 0.2),
        ("0.2", 0.2),
        (True, 0.2),
    ],
)
def test_section_dimensions_must_be_finite_and_positive(dimensions):
    with pytest.raises(ValueError):
        Seccion.seccion(21, *dimensions)


@pytest.mark.parametrize(
    "fy, Es",
    [
        (0, 200000),
        (-1, 200000),
        (np.nan, 200000),
        (420, 0),
        (420, -1),
        (420, np.inf),
        (True, 200000),
        (420, np.bool_(True)),
        (None, 200000),
        ("420", 200000),
        (420, None),
        (420, "200000"),
    ],
)
def test_steel_properties_must_be_finite_and_positive(fy, Es):
    with pytest.raises(ValueError):
        Seccion.seccion_varilla("#6", fy, Es)


@pytest.mark.parametrize("label", ["#99", "Tag", None])
def test_unknown_bar_label_is_rejected(label):
    with pytest.raises(ValueError):
        Seccion.seccion_varilla(label, 420, 200000)


@pytest.mark.parametrize(
    "bar_data",
    [[0, 71], [9.5, -1], [np.nan, 71], [9.5, np.inf], ["9.5", 71], [9.5, None]],
)
def test_bar_dimensions_must_be_finite_and_positive(monkeypatch, bar_data):
    monkeypatch.setitem(public_data.steel_bars, "#3", bar_data)
    with pytest.raises(ValueError):
        Seccion.seccion_varilla("#3", 420, 200000)


@pytest.mark.parametrize("count", [1, 2.5, True])
def test_bar_counts_must_be_integers_at_least_two(count):
    section = Seccion.seccion(21, 0.4, 0.25)
    bar = Seccion.seccion_varilla("#6", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    with pytest.raises(ValueError):
        section.set_ref_sim(count, 2, bar, bar, tie, 0.04)


@pytest.mark.parametrize("cover", [0, -0.01, np.nan, np.inf, None, "0.04", True])
def test_cover_must_be_finite_and_positive(cover):
    section = Seccion.seccion(21, 0.4, 0.25)
    bar = Seccion.seccion_varilla("#6", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    with pytest.raises(ValueError):
        section.set_ref_sim(2, 2, bar, bar, tie, cover)


@pytest.mark.parametrize(
    "layout, dimensions",
    [
        ("intercalado", (0.1, 0.25)),
        ("intercalado", (0.4, 0.1)),
        ("esquinero", (0.1, 0.25)),
        ("esquinero", (0.4, 0.1)),
    ],
)
def test_reinforcement_must_have_positive_spacing(layout, dimensions):
    section = Seccion.seccion(21, *dimensions)
    bar = Seccion.seccion_varilla("#6", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    with pytest.raises(ValueError):
        section.set_ref_sim(2, 2, bar, bar, tie, 0.04, opcion=layout)


def test_search_c_rejects_force_delta_below_machine_precision(monkeypatch):
    section = Seccion.seccion(21, 0.4, 0.25)
    forces = iter((1.0, np.nextafter(1.0, np.inf)))
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: Seccion.FiResult(
            next(forces), 0, 0, 1, None
        ),
    )
    with pytest.raises(RuntimeError, match="p2-p1"):
        Seccion.buscar_c(section, 3.0, 0)


@pytest.mark.parametrize(
    "target, angle, depth",
    [
        (np.nan, 0, None),
        (np.inf, 0, None),
        (None, 0, None),
        (1, np.nan, None),
        (1, "0", None),
        (1, 0, np.inf),
        (1, 0, -0.01),
        (1, 0, "0.1"),
    ],
)
def test_search_c_rejects_invalid_inputs(monkeypatch, target, angle, depth):
    section = Seccion.seccion(21, 0.4, 0.25)
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: pytest.fail("solver must reject inputs first"),
    )
    with pytest.raises(ValueError):
        Seccion.buscar_c(section, target, angle, depth)


def test_search_c_does_not_exceed_iteration_limit(monkeypatch):
    section = Seccion.seccion(21, 0.4, 0.25)
    calls = []

    def fake_fi_result(*args, **kwargs):
        calls.append(None)
        return Seccion.FiResult(len(calls), 0, 0, 1, None)

    monkeypatch.setitem(Seccion.il, "ic", 2)
    monkeypatch.setattr(Seccion, "_tolerancia_fuerza", lambda sec: 0.001)
    monkeypatch.setattr(Seccion, "fi_result", fake_fi_result)
    with pytest.raises(RuntimeError, match="máximo 2"):
        Seccion.buscar_c(section, 10.0, 0)
    assert len(calls) == 4


def test_search_c_returns_if_converged_on_last_allowed_iteration(monkeypatch):
    section = Seccion.seccion(21, 0.4, 0.25)
    calls = []

    def fake_fi_result(*args, **kwargs):
        calls.append(None)
        return Seccion.FiResult(len(calls), 0, 0, 1, None)

    monkeypatch.setitem(Seccion.il, "ic", 2)
    monkeypatch.setattr(Seccion, "_tolerancia_fuerza", lambda sec: 0.001)
    monkeypatch.setattr(Seccion, "fi_result", fake_fi_result)
    Seccion.buscar_c(section, 4.0, 0)
    assert len(calls) == 4


@pytest.mark.parametrize(
    "target, moment_x, moment_y, angle",
    [
        (np.nan, 1, 0, None),
        (1, np.inf, 0, None),
        (1, 0, np.nan, None),
        (1, 1, 0, np.inf),
    ],
)
def test_search_point_rejects_nonfinite_inputs(
    target, moment_x, moment_y, angle
):
    section = Seccion.seccion(21, 0.4, 0.25)
    with pytest.raises(ValueError):
        Seccion.buscar_punto(
            section, target, moment_x, moment_y, angulo=angle
        )


def test_calc_angle_rejects_zero_moment_vector():
    with pytest.raises(ValueError, match="vector nulo"):
        Seccion.calc_ang(0, 0)


def test_resultant_axial_uses_concrete_and_signed_steel_strength():
    section = _axial_test_section()
    alfa = 1.2
    steel_strength = sum(
        bar.area*bar.fy*alfa*1000 for bar in section.varillas
    )
    concrete_strength = (
        0.85*(section.Ag()-section.As())*section.fc*1000
    )

    compression = Seccion.resultante_axial(section, 1, alfa)
    tension = Seccion.resultante_axial(section, -1, alfa)

    assert compression.F == pytest.approx(concrete_strength+steel_strength)
    assert tension.F == pytest.approx(-steel_strength)
    assert compression.FxX == compression.FxY == 0
    assert tension.FxX == tension.FxY == 0


def test_fi_result_applies_axial_phi_by_sign():
    section = _axial_test_section()

    compression = Seccion.fi_result(
        section, None, None, axial=True, signo=1
    )
    tension = Seccion.fi_result(
        section, None, None, axial=True, signo=-1
    )

    assert compression.phi == public_data.column_design_factors["ficomp"]
    assert tension.phi == public_data.column_design_factors["fitracc"]
    assert compression.phi_F > 0
    assert tension.phi_F < 0


def test_search_point_returns_axial_capacity_for_zero_moments():
    section = _axial_test_section()

    compression = Seccion.buscar_punto(section, 1, 0, 0)
    compression_other_load = Seccion.buscar_punto(section, 1000, 0, 0)
    tension = Seccion.buscar_punto(section, -1, 0, 0)

    assert isinstance(compression, Seccion.AxialResult)
    assert compression.phi_P == pytest.approx(compression_other_load.phi_P)
    assert compression.signo == 1
    assert tension.signo == -1
    assert compression.phi_P > 0
    assert tension.phi_P < 0


@pytest.mark.parametrize(
    "moment_x, moment_y, expected_angle",
    [(0, 1, 90), (1, 0, 0)],
)
def test_search_point_with_one_zero_moment_remains_directional(
    monkeypatch, moment_x, moment_y, expected_angle
):
    section = Seccion.seccion(21, 0.4, 0.25)
    monkeypatch.setattr(Seccion, "buscar_c", lambda *args, **kwargs: 0.1)
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: Seccion.FiResult(
            10, moment_x, moment_y, 0.65, None
        ),
    )

    result = Seccion.buscar_punto(
        section, 10, moment_x, moment_y
    )

    assert isinstance(result, Seccion.PuntoResult)
    assert result.angulo == pytest.approx(expected_angle)
    assert result.c == pytest.approx(0.1)


def test_search_point_classifies_zero_axial_load_as_tension():
    result = Seccion.buscar_punto(_axial_test_section(), 0, 0, 0)

    assert isinstance(result, Seccion.AxialResult)
    assert result.signo == -1
    assert result.phi_P < 0


def test_axial_result_requires_reinforcement():
    section = Seccion.seccion(21, 0.4, 0.25)

    with pytest.raises(ValueError, match="No se han ingresado varillas"):
        Seccion.buscar_punto(section, 1, 0, 0)


def test_interaction_index_uses_axial_demand_capacity_ratio():
    section = _axial_test_section()
    solicitation = design_col.solicitation(1, 0, 0, 0, 0, 0)
    axial_capacity = Seccion.buscar_punto(section, solicitation.P, 0, 0)

    assert design_col.indice_flco(section, solicitation) == pytest.approx(
        solicitation.P/axial_capacity.phi_P
    )


def test_search_point_forwards_initial_depth_to_search_c(monkeypatch):
    section = Seccion.seccion(21, 0.4, 0.25)
    initial_depth = 0.1
    initial_depths = []
    monkeypatch.setattr(
        Seccion,
        "buscar_c",
        lambda sec, target, angle, c=None: (
            initial_depths.append(c) or c
        ),
    )
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: Seccion.FiResult(10, 1, 0, 1, None),
    )
    result = Seccion.buscar_punto(
        section, 10, 1, 0, angulo=0, c=initial_depth
    )
    assert result.c == initial_depth
    assert initial_depths == [initial_depth]


def test_search_point_bounds_first_inner_iteration_loop(monkeypatch):
    section = Seccion.seccion(21, 0.4, 0.25)
    depths = iter([0.5, 0.515, 0.5, 0.5075, 0.515, 0.5])
    angles = iter([0.015, 0, 0.015, 0])
    monkeypatch.setitem(Seccion.il, "ip", 1)
    monkeypatch.setitem(Seccion.il, "errA", 0.01)
    monkeypatch.setitem(Seccion.il, "errC", 0.01)
    monkeypatch.setattr(Seccion, "_tolerancia_fuerza", lambda sec: 0.001)
    monkeypatch.setattr(
        Seccion,
        "buscar_c",
        lambda *args, **kwargs: next(depths),
    )
    monkeypatch.setattr(
        Seccion,
        "buscar_ang",
        lambda *args, **kwargs: next(angles),
    )
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: Seccion.FiResult(99, 1, 0, 1, None),
    )

    with pytest.raises(RuntimeError, match="ipc=1.*máximo 1"):
        Seccion.buscar_punto(section, 10, 1, 0, angulo=0, c=0.5)


def test_search_point_skips_refinement_when_deltas_are_within_tolerance(
    monkeypatch,
):
    section = Seccion.seccion(21, 0.4, 0.25)
    depths = iter([0.5, 0.5, 0.505, 0.5])
    angles = iter([-0.0025, 0.0025])
    angle_calls = []
    monkeypatch.setitem(Seccion.il, "ip", 2)
    monkeypatch.setitem(Seccion.il, "errA", 0.01)
    monkeypatch.setitem(Seccion.il, "errC", 0.01)
    monkeypatch.setattr(Seccion, "_tolerancia_fuerza", lambda sec: 0.001)
    monkeypatch.setattr(
        Seccion,
        "buscar_c",
        lambda *args, **kwargs: next(depths),
    )

    def fake_buscar_ang(*args, **kwargs):
        angle_calls.append(None)
        return next(angles)

    monkeypatch.setattr(Seccion, "buscar_ang", fake_buscar_ang)
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: Seccion.FiResult(99, 1, 0, 1, None),
    )

    Seccion.buscar_punto(section, 10, 1, 0, angulo=0, c=0.5)

    assert len(angle_calls) == 2


def test_force_tolerance_scales_to_about_one_millinewton_for_50cm_section():
    section = Seccion.seccion(35, 0.5, 0.5)
    assert Seccion._tolerancia_fuerza(section) == pytest.approx(0.001)


def test_search_with_fi_preserves_supplied_initial_depth(monkeypatch):
    observed_depths = []

    class Result:
        phi_FxX = 1
        phi_FxY = 0

    def fake_fi_result(section, angle, depth):
        observed_depths.append(depth)
        return Result()

    monkeypatch.setattr(curvas.s, "fi_result", fake_fi_result)
    initial_depth = 0.08

    result = curvas.buscar_punto_with_fi(
        object(), fi=0.65, asol=0, angulo=0, c=initial_depth
    )

    assert result.c == initial_depth
    assert observed_depths == [initial_depth]


@pytest.mark.parametrize(
    "fi",
    [np.nan, np.inf, None, "0.75", True, 0.649, 0.901],
)
def test_search_with_fi_rejects_invalid_phi_factor(fi):
    with pytest.raises(ValueError, match="fi debe ser finito"):
        curvas.buscar_punto_with_fi(object(), fi, 0)


@pytest.mark.parametrize("fi", [0.65, 0.90])
def test_search_with_fi_accepts_phi_factor_bounds(monkeypatch, fi):
    class Result:
        phi_FxX = 1
        phi_FxY = 0

    monkeypatch.setattr(curvas.s, "fi_result", lambda *args: Result())

    result = curvas.buscar_punto_with_fi(
        object(), fi, 0, angulo=0, c=0.08
    )

    assert result.angulo == 0


@pytest.mark.parametrize(
    "asol, angle",
    [
        (np.nan, None),
        (np.inf, None),
        (None, None),
        (0, np.nan),
        (0, np.inf),
        (0, "0"),
    ],
)
def test_search_with_fi_rejects_invalid_angles(asol, angle):
    with pytest.raises(ValueError, match="asol debe ser finito|angulo debe ser finito"):
        curvas.buscar_punto_with_fi(object(), 0.75, asol, angulo=angle)


@pytest.mark.parametrize(
    "sv, angle",
    [
        (0, 0),
        (-1, 0),
        (1.5, 0),
        (np.inf, 0),
        (None, 0),
        (True, 0),
        (3, np.nan),
        (3, None),
    ],
)
def test_vertical_rejects_invalid_smoothing_count_or_angle(sv, angle):
    with pytest.raises(ValueError):
        curvas.vertical(object(), angle, sv)


def test_minimum_depth_uses_maximum_perpendicular_corner_distance():
    section = Seccion.seccion(21, 0.4, 0.25)
    assert Seccion.profundidad_minima(section, 0) == pytest.approx(0.00025)
    assert Seccion.profundidad_minima(section, 90) == pytest.approx(0.0004)


@pytest.mark.parametrize("factor", [0, 0.5, 0.999])
def test_concrete_result_rejects_depth_below_minimum(factor):
    section = Seccion.seccion(21, 0.4, 0.25)
    c_min = Seccion.profundidad_minima(section, 0)
    with pytest.raises(ValueError, match="0.001"):
        Seccion.result_conc(section, 0, factor*c_min)


def test_concrete_result_accepts_minimum_depth():
    section = Seccion.seccion(21, 0.4, 0.25)
    c_min = Seccion.profundidad_minima(section, 0)
    result = Seccion.result_conc(section, 0, c_min)
    assert np.isfinite(result.F)


def test_search_c_rejects_guess_below_minimum(monkeypatch):
    section = Seccion.seccion(21, 0.4, 0.25)
    c_min = Seccion.profundidad_minima(section, 0)
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: pytest.fail("solver must reject the guess first"),
    )
    with pytest.raises(ValueError, match="al menos"):
        Seccion.buscar_c(section, 1, 0, c_min*0.5)


def test_search_c_keeps_all_guesses_above_minimum(monkeypatch):
    section = Seccion.seccion(21, 0.0001, 1.0)
    c_min = Seccion.profundidad_minima(section, 0)
    evaluated_depths = []

    def fake_fi_result(*args, **kwargs):
        evaluated_depths.append(args[2])
        return Seccion.FiResult(len(evaluated_depths), 0, 0, 1, None)

    monkeypatch.setitem(Seccion.il, "ic", 1)
    monkeypatch.setattr(Seccion, "_tolerancia_fuerza", lambda sec: 0.001)
    monkeypatch.setattr(Seccion, "fi_result", fake_fi_result)
    with pytest.raises(RuntimeError):
        Seccion.buscar_c(section, 10, 0)
    assert evaluated_depths
    assert all(c >= c_min for c in evaluated_depths)


@pytest.mark.parametrize("layout", ["intercalado", "esquinero"])
def test_alternate_bars_must_fit_inside_the_section(layout):
    section = Seccion.seccion(21, 0.25, 0.25)
    corner = Seccion.seccion_varilla("#3", 420, 200000)
    alternate = Seccion.seccion_varilla("#10", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    with pytest.raises(ValueError, match="espacio disponible"):
        section.set_ref_sim(14, 2, corner, alternate, tie, 0.04, opcion=layout)


@pytest.mark.parametrize("layout", ["intercalado", "esquinero"])
def test_bars_must_not_touch_or_overlap(layout):
    section = Seccion.seccion(21, 0.4, 0.25)
    bar = Seccion.seccion_varilla("#6", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    with pytest.raises(ValueError, match="tocan o se superponen"):
        section.set_ref_sim(20, 2, bar, bar, tie, 0.04, opcion=layout)


@pytest.mark.parametrize("layout", ["intercalado", "esquinero"])
@pytest.mark.parametrize("counts", [(2, 2), (2, 3), (3, 2), (3, 3), (4, 5), (5, 4), (7, 6)])
def test_valid_bar_layouts_with_even_and_odd_counts(layout, counts):
    section = Seccion.seccion(21, 0.6, 0.6)
    bar = Seccion.seccion_varilla("#6", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    section.set_ref_sim(*counts, bar, bar, tie, 0.04, opcion=layout)
    assert len(section.varillas) == 2*(counts[0]+counts[1]-2)


@pytest.mark.parametrize("layout", ["invalid", "As", "__dict__", None, 1])
def test_reinforcement_layout_rejects_unsupported_options(layout):
    section = Seccion.seccion(21, 0.4, 0.25)
    bar = Seccion.seccion_varilla("#6", 420, 200000)
    tie = Seccion.seccion_varilla("#3", 420, 200000)
    with pytest.raises(ValueError):
        section.set_ref_sim(2, 2, bar, bar, tie, 0.04, opcion=layout)
    assert len(section.refXY) == 0


@pytest.mark.parametrize(
    "generator",
    [curvas.fatcircle, curvas.h_ang_sol, curvas.h_ang_ejeN],
)
@pytest.mark.parametrize("div", [0, -1, np.nan, np.inf, None, "10", True])
def test_curve_generators_reject_invalid_divisions(generator, div):
    with pytest.raises(ValueError):
        generator(None, div, 0, 90, 0)


@pytest.mark.parametrize(
    "generator",
    [curvas.fatcircle, curvas.h_ang_sol, curvas.h_ang_ejeN],
)
@pytest.mark.parametrize(
    "angles",
    [(np.nan, 90), (0, np.inf), (None, 90), ("0", 90), (0, "90")],
)
def test_curve_generators_reject_nonfinite_or_nonnumeric_angles(generator, angles):
    with pytest.raises(ValueError):
        generator(None, 10, angles[0], angles[1], 0)


@pytest.mark.parametrize(
    "x, y",
    [
        (None, 0.8),
        ("0.8", 0.8),
        (np.nan, 0.8),
        (np.inf, 0.8),
        (True, 0.8),
        (np.array([0.8]), 0.8),
        (0.8, None),
        (0.8, "0.8"),
        (0.8, np.nan),
        (0.8, np.inf),
        (0.8, False),
        (0.8, np.array([0.8])),
        (0, 0.8),
        (1, 0.8),
        (0.2, 0.3),
    ],
)
def test_n_fatcircle_rejects_invalid_coordinates(x, y):
    with pytest.raises(ValueError, match="fuera del rango"):
        curvas.n_fatcircle(x, y)


@pytest.mark.parametrize(
    "moments",
    [
        1,
        (1, 2, 3),
        (0, 1, -1, -1),
        (1, 1, 1, -1),
        (1, 1, -1, np.nan),
    ],
)
def test_fatcircle_rejects_invalid_cardinal_moments(moments):
    with pytest.raises(ValueError, match="fatcircle:"):
        curvas.fatcircle(None, 10, 0, 90, 0, M=moments)


@pytest.mark.parametrize("moment_x, moment_y", [(0, 1), (1, 0), (0, 0)])
def test_n_fatcircle_45_rejects_zero_moments_before_solving(
    monkeypatch, moment_x, moment_y
):
    monkeypatch.setattr(
        curvas.s,
        "buscar_punto",
        lambda *args, **kwargs: pytest.fail("solver must not run"),
    )

    with pytest.raises(ValueError, match="Mx y My deben ser finitos y no nulos"):
        curvas.n_fatcircle_45(None, 1, moment_x, moment_y)


@pytest.mark.parametrize("symmetry", [None, "invalid", "Doble", 1, ["doble"]])
def test_fi_mn_cardinal_rejects_invalid_symmetry_before_solving(
    monkeypatch, symmetry
):
    monkeypatch.setattr(
        curvas.s,
        "buscar_punto",
        lambda *args, **kwargs: pytest.fail("solver must not run"),
    )

    with pytest.raises(ValueError, match="simetría no definida"):
        curvas.fiMn_cardinal(None, 0, simetria=symmetry)


@pytest.mark.parametrize("method", ["fatcircle", "ang_sol", "ang_eje"])
@pytest.mark.parametrize(
    "angles, expected",
    [
        ((-30, 30), (330, 30)),
        ((-450, -90), (270, 270)),
    ],
)
def test_horizontal_normalizes_angles_before_dispatch(
    monkeypatch, method, angles, expected
):
    received = []

    def fake_curve(section, div, angi, angf, Pu):
        received.append((angi, angf))
        return "curve"

    monkeypatch.setattr(curvas, {
        "fatcircle": "fatcircle",
        "ang_sol": "h_ang_sol",
        "ang_eje": "h_ang_ejeN",
    }[method], fake_curve)
    result = curvas.horizontal(
        None, 1, metodo=method, div=10, angi=angles[0], angf=angles[1]
    )
    assert result == "curve"
    assert received == [expected]


@pytest.mark.parametrize("generator", [curvas.h_ang_sol, curvas.h_ang_ejeN])
def test_horizontal_generators_do_not_solve_past_requested_end(
    monkeypatch, generator
):
    searches = []
    monkeypatch.setattr(
        Seccion,
        "fi_result",
        lambda *args, **kwargs: Seccion.FiResult(1, 2, 3, 1, None),
    )
    if generator is curvas.h_ang_sol:
        def fake_search(*args, **kwargs):
            searches.append(None)
            return Seccion.PuntoResult(0, 0.1)

        monkeypatch.setattr(Seccion, "buscar_punto", fake_search)
    else:
        def fake_search(*args, **kwargs):
            searches.append(None)
            return 0.1

        monkeypatch.setattr(Seccion, "buscar_c", fake_search)

    points = generator(None, 2, 0, 45, 10)
    assert len(points) == 2
    assert len(searches) == 2
