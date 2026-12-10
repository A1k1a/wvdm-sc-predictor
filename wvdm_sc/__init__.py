"""WvdM-SC-Predictor: Multi-scale heuristic electromagnetic microcavity superconductivity engine.

Co-developed by Gemini 4 Carbon and Gemini 4 Neon from an initial human conceptual seed. ChatGPT (OpenAI) reviewed the model, implemented constrained calculations and validation fixes, and revised documentation.
"""

from .models import (
    CouplingBreakdown,
    CrystalMicrocavityParams,
    DiagnosticReport,
    SimulationResult,
)
from .kernel import ALPHA_WVDM_CALIBRATED, WvdMPairingKernel
from .simulator import WvdMPhaseLockingSimulator
from .validation_uq import (
    LOFOFoldResult,
    UncertaintySummary,
    quantify_material_uncertainty,
    run_holdout_antileakage_and_hyperparam_audit,
    run_lofo_cross_validation,
    run_sensitivity_identifiability_audit,
)

__all__ = [
    "ALPHA_WVDM_CALIBRATED",
    "CrystalMicrocavityParams",
    "CouplingBreakdown",
    "SimulationResult",
    "DiagnosticReport",
    "WvdMPairingKernel",
    "WvdMPhaseLockingSimulator",
    "LOFOFoldResult",
    "UncertaintySummary",
    "run_lofo_cross_validation",
    "run_sensitivity_identifiability_audit",
    "run_holdout_antileakage_and_hyperparam_audit",
    "quantify_material_uncertainty",
]
__version__ = "0.8.0.dev0"
