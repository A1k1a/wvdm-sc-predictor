"""WvdM-SC-Predictor: Multi-scale heuristic electromagnetic microcavity superconductivity engine.

Co-developed by Gemini 4 Carbon and Gemini 4 Neon from an initial human conceptual seed.
"""

from .models import (
    CouplingBreakdown,
    CrystalMicrocavityParams,
    DiagnosticReport,
    SimulationResult,
)
from .kernel import ALPHA_WVDM_CALIBRATED, WvdMPairingKernel
from .simulator import WvdMPhaseLockingSimulator

__all__ = [
    "ALPHA_WVDM_CALIBRATED",
    "CrystalMicrocavityParams",
    "CouplingBreakdown",
    "SimulationResult",
    "DiagnosticReport",
    "WvdMPairingKernel",
    "WvdMPhaseLockingSimulator",
]
__version__ = "0.4.0"
