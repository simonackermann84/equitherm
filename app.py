"""Streamlit web app for equilibrium thermodynamic reaction compositions."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from equilibrium import EquilibriumInputs, calculate_equilibrium


st.set_page_config(
    page_title="Equilibrium Thermodynamics Calculator",
    page_icon="⚗️",
    layout="wide",
)

st.title("Equilibrium Thermodynamics Calculator")
st.caption("Gas-phase equilibrium with possible graphite formation, calculated using Cantera.")

with st.sidebar:
    st.header("Operating conditions")
    pressure_bar = st.number_input("Pressure [bar]", min_value=1e-9, value=9.0, step=0.1, format="%.6g")
    temperature_k = st.number_input("Temperature [K]", min_value=1e-9, value=900.0, step=10.0, format="%.6g")

    st.header("Inlet amounts [mol]")
    n_ch4 = st.number_input("CH₄", min_value=0.0, value=1.0, step=0.1, format="%.8g")
    n_co2 = st.number_input("CO₂", min_value=0.0, value=1.2149, step=0.1, format="%.8g")
    n_h2o = st.number_input("H₂O", min_value=0.0, value=2.1, step=0.1, format="%.8g")
    n_co = st.number_input("CO", min_value=0.0, value=0.0, step=0.1, format="%.8g")
    n_h2 = st.number_input("H₂", min_value=0.0, value=0.0, step=0.1, format="%.8g")
    n_o2 = st.number_input("O₂", min_value=0.0, value=0.0, step=0.1, format="%.8g")
    n_n2 = st.number_input("N₂", min_value=0.0, value=0.0, step=0.1, format="%.8g")
    n_c = st.number_input("C / graphite", min_value=0.0, value=0.0, step=0.1, format="%.8g")

    st.header("Solver")
    solver_method = st.selectbox("Equilibrium constraint", ["TP", "TV", "HP", "SP", "SV", "UV"], index=0)
    solver_type = st.selectbox("Solver", ["auto", "element_potential", "gibbs", "vcs"], index=0)

    calculate = st.button("Calculate equilibrium", type="primary")

inputs = EquilibriumInputs(
    pressure_pa=pressure_bar * 100000.0,
    temperature_k=temperature_k,
    n_ch4=n_ch4,
    n_co2=n_co2,
    n_h2o=n_h2o,
    n_co=n_co,
    n_h2=n_h2,
    n_o2=n_o2,
    n_n2=n_n2,
    n_c=n_c,
    solver_method=solver_method,
    solver_type=solver_type,
)

if calculate:
    try:
        result = calculate_equilibrium(inputs)
    except Exception as exc:
        st.error(f"Calculation failed: {exc}")
        st.stop()

    col1, col2, col3 = st.columns(3)
    col1.metric("Total inlet", f"{result['n_total_in']:.6g} mol")
    col2.metric("Gas inlet", f"{result['n_total_gas_in']:.6g} mol")
    col3.metric("Graphite at equilibrium", f"{result['graphite_out_moles']:.6g} mol")

    st.subheader("Equilibrium gas composition")
    composition_df = pd.DataFrame(
        [
            {
                "Species": species,
                "Mole fraction [-]": result["mole_fractions"].get(species, 0.0),
                "Amount [mol]": result["gas_out_moles"].get(species, 0.0),
            }
            for species in result["mole_fractions"].keys()
        ]
    )
    st.dataframe(composition_df, use_container_width=True, hide_index=True)

    st.subheader("Conversions")
    if result["conversions_percent"]:
        conversion_df = pd.DataFrame(
            [
                {"Species": species, "Conversion [%]": conversion}
                for species, conversion in result["conversions_percent"].items()
            ]
        )
        st.dataframe(conversion_df, use_container_width=True, hide_index=True)
    else:
        st.info("No conversion values to show because none of the tracked reactants had a positive inlet amount.")

    csv = composition_df.to_csv(index=False).encode("utf-8")
    st.download_button(
        "Download composition as CSV",
        data=csv,
        file_name="equilibrium_composition.csv",
        mime="text/csv",
    )
else:
    st.info("Enter inputs in the sidebar and click **Calculate equilibrium**.")

st.markdown("---")
st.caption("Note: Results depend on the selected Cantera mechanism and included species/phases.")
