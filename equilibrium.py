"""
Equilibrium thermodynamics calculation backend.

Based on the original script by Simon Ackermann.
This module contains no Streamlit code, so it can also be tested separately.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple

import cantera as ct


# Species to report from the gas phase. These are available in gri30.yaml.
REPORT_SPECIES: List[str] = [
    "CH4", "CO2", "H2O", "CO", "H2", "O2", "O", "H", "CH3",
    "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "C3H7", "C3H8",
    "OH", "CH2O", "CH3OH", "CH3CHO", "N2", "HCN", "NH3",
]

INLET_GAS_SPECIES: List[str] = ["CH4", "CO2", "H2O", "CO", "H2", "O2", "N2"]


@dataclass(frozen=True)
class EquilibriumInputs:
    pressure_pa: float = 9.0e5
    temperature_k: float = 900.0
    n_ch4: float = 1.0
    n_co2: float = 1.2149
    n_h2o: float = 2.1
    n_co: float = 0.0
    n_h2: float = 0.0
    n_o2: float = 0.0
    n_n2: float = 0.0
    n_c: float = 0.0
    solver_method: str = "TP"  # TP, TV, HP, SP, SV, UV
    solver_type: str = "auto"  # element_potential, gibbs, vcs, auto


def _load_graphite_phase() -> ct.Solution:
    """Load graphite in a way that works for common Cantera installations."""
    candidates: List[Tuple[str, str | None]] = [
        ("graphite.yaml", "graphite"),
        ("graphite.yaml", None),
        ("graphite.xml", None),  # fallback for older installations
    ]
    last_error: Exception | None = None

    for mechanism, phase in candidates:
        try:
            if phase is None:
                return ct.Solution(mechanism)
            return ct.Solution(mechanism, phase)
        except Exception as exc:  # pragma: no cover - depends on local Cantera data files
            last_error = exc

    raise RuntimeError(
        "Could not load a graphite phase. Try installing a recent Cantera version "
        "or add graphite.yaml/graphite.xml to the project."
    ) from last_error


def calculate_equilibrium(inputs: EquilibriumInputs) -> Dict[str, object]:
    """Calculate equilibrium gas composition and graphite amount.

    Returns a dictionary with inlet totals, outlet moles, mole fractions,
    conversion values, and metadata.
    """
    inlet_moles = {
        "CH4": inputs.n_ch4,
        "CO2": inputs.n_co2,
        "H2O": inputs.n_h2o,
        "CO": inputs.n_co,
        "H2": inputs.n_h2,
        "O2": inputs.n_o2,
        "N2": inputs.n_n2,
    }

    if inputs.pressure_pa <= 0:
        raise ValueError("Pressure must be greater than zero Pa.")
    if inputs.temperature_k <= 0:
        raise ValueError("Temperature must be greater than zero K.")
    if any(value < 0 for value in inlet_moles.values()) or inputs.n_c < 0:
        raise ValueError("Molar inputs must not be negative.")

    n_total_in = sum(inlet_moles.values()) + inputs.n_c
    n_total_gas_in = sum(inlet_moles.values())
    if n_total_in <= 0:
        raise ValueError("At least one inlet amount must be greater than zero.")

    gas = ct.Solution("gri30.yaml")
    carbon = _load_graphite_phase()

    # Cantera accepts unnormalized mole amounts in X and normalizes internally.
    gas.TPX = inputs.temperature_k, inputs.pressure_pa, inlet_moles

    phases = [(gas, n_total_gas_in), (carbon, inputs.n_c)]
    mixture = ct.Mixture(phases)
    mixture.T = inputs.temperature_k
    mixture.P = inputs.pressure_pa
    mixture.equilibrate(
        inputs.solver_method,
        solver=inputs.solver_type,
        max_steps=20000,
        log_level=0,
    )

    mole_fractions = {
        species: float(gas.X[gas.species_index(species)])
        for species in REPORT_SPECIES
        if species in gas.species_names
    }

    x = mole_fractions
    x_h_total = (
        4 * x.get("CH4", 0.0) + 2 * x.get("H2", 0.0) + 2 * x.get("H2O", 0.0)
        + x.get("H", 0.0) + 3 * x.get("CH3", 0.0)
        + 2 * x.get("C2H2", 0.0) + 3 * x.get("C2H3", 0.0)
        + 4 * x.get("C2H4", 0.0) + 5 * x.get("C2H5", 0.0)
        + 6 * x.get("C2H6", 0.0) + 7 * x.get("C3H7", 0.0)
        + 8 * x.get("C3H8", 0.0) + x.get("OH", 0.0)
        + 2 * x.get("CH2O", 0.0) + 4 * x.get("CH3OH", 0.0)
        + 4 * x.get("CH3CHO", 0.0) + x.get("HCN", 0.0)
        + 3 * x.get("NH3", 0.0)
    )
    x_o_total = (
        x.get("H2O", 0.0) + 2 * x.get("CO2", 0.0) + x.get("CO", 0.0)
        + 2 * x.get("O2", 0.0) + x.get("O", 0.0)
        + x.get("CH2O", 0.0) + x.get("CH3OH", 0.0) + x.get("CH3CHO", 0.0)
    )

    inlet_h_atoms = 4 * inputs.n_ch4 + 2 * inputs.n_h2o + 2 * inputs.n_h2
    inlet_o_atoms = 2 * inputs.n_co2 + inputs.n_h2o + inputs.n_co + 2 * inputs.n_o2

    if x_h_total > 0.0:
        scaling_factor = inlet_h_atoms / x_h_total
    elif x_o_total > 0.0:
        scaling_factor = inlet_o_atoms / x_o_total
    else:
        # This handles pure N2 or pure graphite cases.
        scaling_factor = n_total_gas_in

    gas_out_moles = {
        species: mole_fraction * scaling_factor
        for species, mole_fraction in mole_fractions.items()
    }

    # Prefer robust phase lookup instead of hard-coded mixture species index.
    try:
        graphite_moles = float(mixture.phase_moles(1))
    except Exception:
        graphite_moles = 0.0
        for i, name in enumerate(mixture.species_names):
            if name.lower() in {"c(gr)", "graphite", "c"}:
                graphite_moles += float(mixture.species_moles[i])

    conversions = {}
    for species in ["CH4", "CO2", "H2O", "CO", "H2", "O2"]:
        inlet = inlet_moles.get(species, 0.0)
        if inlet > 0:
            conversions[species] = 100.0 * (1.0 - gas_out_moles.get(species, 0.0) / inlet)

    return {
        "inputs": inputs,
        "inlet_moles": inlet_moles | {"C_graphite": inputs.n_c},
        "n_total_in": n_total_in,
        "n_total_gas_in": n_total_gas_in,
        "mole_fractions": mole_fractions,
        "gas_out_moles": gas_out_moles,
        "graphite_out_moles": graphite_moles,
        "conversions_percent": conversions,
        "scaling_factor": scaling_factor,
        "solver_method": inputs.solver_method,
        "solver_type": inputs.solver_type,
    }
