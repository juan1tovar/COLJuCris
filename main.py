import matplotlib.pyplot as plt
import numpy as np
import streamlit as st

import Seccion as s
import curvas
import public_data as pd


BAR_OPTIONS = [tag for tag in pd.steel_bars if tag != "Tag"]
LAYOUT_OPTIONS = {
    "Intercalado": "intercalado",
    "Esquinero": "esquinero",
}
CURVE_OPTIONS = {
    "Interacción vertical P–M": "vertical",
    "Interacción 3D P–Mx–My": "3d",
    "Interacción horizontal Mx–My": "horizontal",
}
HORIZONTAL_METHODS = {
    "FatCircle": "fatcircle",
    "Por ángulo de solicitación": "ang_sol",
    "Por ángulo del eje neutro": "ang_eje",
}


def build_section(
    fc,
    lado_x,
    lado_y,
    barras_x,
    barras_y,
    barra_esquina,
    barra_alterna,
    estribo,
    recubrimiento,
    distribucion,
):
    section = s.seccion(fc, lado_x, lado_y)
    bar_corner = s.seccion_varilla(barra_esquina, 420, 200000)
    bar_alternate = s.seccion_varilla(barra_alterna, 420, 200000)
    tie = s.seccion_varilla(estribo, 420, 200000)
    section.set_ref_sim(
        barras_x,
        barras_y,
        bar_corner,
        bar_alternate,
        tie,
        recubrimiento,
        opcion=distribucion,
    )
    return section


def section_figure(section):
    figure, axis = plt.subplots(figsize=(6, 5))
    corners = np.vstack((section.esquinas(), section.esquinas()[0]))
    axis.plot(corners[:, 0], corners[:, 1], color="#164b8b", linewidth=2)
    axis.scatter(
        section.refXY[:, 0],
        section.refXY[:, 1],
        color="#d04a35",
        label="Barras longitudinales",
        zorder=3,
    )
    axis.set_aspect("equal", adjustable="box")
    axis.set_xlabel("X [m]")
    axis.set_ylabel("Y [m]")
    axis.set_title("Sección transversal")
    axis.grid(True, alpha=0.3)
    axis.legend()
    figure.tight_layout()
    return figure


def interaction_figure(section, curve_type, angle, subdivisions, pu, start, end, method):
    if curve_type == "horizontal":
        points = np.asarray(
            curvas.horizontal(
                section,
                pu,
                metodo=method,
                div=subdivisions,
                angi=start,
                angf=end,
            ),
            dtype=float,
        )
        figure, axis = plt.subplots(figsize=(8, 6))
        axis.plot(points[:, 0], points[:, 1], "o-", markersize=3)
        axis.set_xlabel("Mx [kN·m]")
        axis.set_ylabel("My [kN·m]")
        axis.set_title("Curva horizontal para Pu = {:.3g} kN".format(pu))
        axis.grid(True, alpha=0.3)
    else:
        points = np.asarray(curvas.vertical(section, angle, subdivisions), dtype=float)
        if curve_type == "3d":
            figure = plt.figure(figsize=(8, 6))
            axis = figure.add_subplot(111, projection="3d")
            axis.plot(points[:, 1], points[:, 2], points[:, 0], "o-", markersize=2)
            axis.set_xlabel("Mx [kN·m]")
            axis.set_ylabel("My [kN·m]")
            axis.set_zlabel("P [kN]")
            axis.set_title("Superficie de interacción para θ = {:.3g}°".format(angle))
        else:
            figure, axis = plt.subplots(figsize=(8, 6))
            moment = np.hypot(points[:, 1], points[:, 2])
            axis.plot(moment, points[:, 0], "o-", markersize=3)
            axis.set_xlabel("M resultante [kN·m]")
            axis.set_ylabel("P [kN]")
            axis.set_title("Curva vertical para θ = {:.3g}°".format(angle))
            axis.grid(True, alpha=0.3)
    figure.tight_layout()
    return figure


def main():
    st.set_page_config(page_title="COLJuCris", page_icon="🏗️", layout="wide")
    st.title("COLJuCris")
    st.caption("Análisis local de columnas de concreto reforzado")

    with st.sidebar:
        st.header("Configuración de la sección")
        with st.form("section_form"):
            fc = st.number_input("f'c [MPa]", min_value=0.001, value=28.0, step=1.0)
            lado_x = st.number_input("Lado X [m]", min_value=0.001, value=0.6, step=0.05)
            lado_y = st.number_input("Lado Y [m]", min_value=0.001, value=0.3, step=0.05)
            barras_x = st.number_input(
                "Barras longitudinales en X", min_value=2, value=4, step=1
            )
            barras_y = st.number_input(
                "Barras longitudinales en Y", min_value=2, value=4, step=1
            )
            barra_esquina = st.selectbox("Barra de esquina", BAR_OPTIONS, index=2)
            barra_alterna = st.selectbox("Barra alterna", BAR_OPTIONS, index=2)
            estribo = st.selectbox("Diámetro del estribo", BAR_OPTIONS, index=0)
            recubrimiento = st.number_input(
                "Recubrimiento al estribo [m]",
                min_value=0.0001,
                value=0.04,
                step=0.005,
                format="%.4f",
            )
            distribucion_label = st.selectbox(
                "Distribución del refuerzo", list(LAYOUT_OPTIONS), index=1
            )
            create_section = st.form_submit_button(
                "Crear / actualizar sección", type="primary"
            )

    if create_section:
        try:
            st.session_state["section"] = build_section(
                fc,
                lado_x,
                lado_y,
                barras_x,
                barras_y,
                barra_esquina,
                barra_alterna,
                estribo,
                recubrimiento,
                LAYOUT_OPTIONS[distribucion_label],
            )
        except (ValueError, RuntimeError) as error:
            st.session_state.pop("section", None)
            st.sidebar.error(str(error))

    section = st.session_state.get("section")
    if section is None:
        st.info("Configura y crea una sección desde el panel lateral para comenzar.")
        st.stop()

    summary, drawing = st.columns([1, 1])
    with summary:
        st.subheader("Sección validada")
        st.metric("Resistencia del concreto", "{:.3g} MPa".format(section.fc))
        st.metric(
            "Dimensiones",
            "{:.3g} × {:.3g} m".format(section.x, section.y),
        )
        st.metric("Barras longitudinales", str(len(section.varillas)))
        st.metric("Área total de acero", "{:.3g} m²".format(section.As()))
    with drawing:
            figure = section_figure(section)
            st.pyplot(figure, width="stretch")
            plt.close(figure)

    st.divider()
    st.subheader("Curvas de interacción")
    with st.sidebar:
        st.header("Cálculo de curvas")
        curve_label = st.selectbox("Tipo de curva", list(CURVE_OPTIONS))
        curve_type = CURVE_OPTIONS[curve_label]
        if curve_type in ("vertical", "3d"):
            angle = st.number_input("Ángulo θ [°]", value=45.0, step=5.0)
            subdivisions = st.number_input(
                "Suavizado", min_value=1, value=3, step=1
            )
            pu, start, end, method = 100.0, 0.0, 360.0, "fatcircle"
        else:
            pu = st.number_input("Pu [kN]", value=100.0, step=10.0)
            start = st.number_input("Ángulo inicial [°]", value=0.0, step=10.0)
            end = st.number_input("Ángulo final [°]", value=360.0, step=10.0)
            subdivisions = st.number_input(
                "Divisiones por cuadrante", min_value=1, value=10, step=1
            )
            method_label = st.selectbox("Método", list(HORIZONTAL_METHODS))
            method = HORIZONTAL_METHODS[method_label]
            angle = 0.0
        generate_curve = st.button("Generar curva", type="primary")

    if generate_curve:
        try:
            with st.spinner("Calculando curva de interacción..."):
                figure = interaction_figure(
                    section,
                    curve_type,
                    angle,
                    subdivisions,
                    pu,
                    start,
                    end,
                    method,
                )
            st.pyplot(figure, width="stretch")
            plt.close(figure)
        except (ValueError, RuntimeError, ZeroDivisionError) as error:
            st.error(str(error))


if __name__ == "__main__":
    main()
