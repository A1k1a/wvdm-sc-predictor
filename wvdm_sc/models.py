"""Core physical data models for WvdM-SC-Predictor v0.3."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional
import numpy as np


@dataclass
class CrystalMicrocavityParams:
    """Stage 1: Crystal electromagnetic microcavity & electronic parameters.

    Explicitly tracks `input_mode` to distinguish literature/DFT-curated benchmark
    regression ('Literature/DFT-Curated') from automated structure-only heuristic
    pre-screening ('Structure-Only Heuristic Prior').
    """

    name: str
    d_inplane: float                # Active in-plane pairing / Bravais distance (Angstrom)
    d_z_intra: float                # Intra-multilayer or coaxial ring stack distance (Angstrom)
    d_z_inter: float                # Inter-unit-cell c-axis spacer distance (Angstrom)
    eff_mass_ratio: float           # Active channel effective mass m* / m_e
    fermi_energy_ev: float          # Active pocket Fermi energy E_F (eV)
    eps_inplane: float              # High-frequency / bridge dielectric constant eps_xy (eps_inf)
    eps_z_intra: float              # Intra-multilayer / axial dielectric constant eps_z_intra
    eps_z_inter: float              # Spacer-block dielectric constant eps_z_inter
    bond_angle_inplane_deg: float   # Effective in-plane waveguide alignment angle (deg)
    bond_angle_z_deg: float         # Effective axial / apical waveguide alignment angle (deg)
    mag_suscept: float              # Local AFM / magnetic flux-closure susceptibility chi_m
    n_planes_per_cell: int = 1      # Conducting planes per multilayer cluster (1, 2, 3...)
    dim_type: str = "2D-Single"     # "3D", "2D-Single", "2D-Bilayer", "2D-Trilayer", "1D-Chain"
    archetype: str = "Linear-Bridge"
    soc_lock_factor: float = 0.0    # Spin-orbit / coaxial axis pinning strength in [0.0, 1.0]
    lattice_stiffness_theta_k: float = 350.0  # Bond Debye stiffness scale Theta_bond (K)
    carrier_occupancy: float = 1.0  # Active carrier occupancy per pairing site in (0, 1]
    static_eps0: float = 20.0       # Static dielectric constant eps_0 (>>100 in polar metals)
    coord_z_inplane: float = 4.0    # Effective in-plane coordination number Z_xy
    coord_z_out: float = 2.0        # Effective out-of-plane / cage coordination number Z_z
    ferromagnetic_moment_mub: float = 0.0  # Bulk ferromagnetic ordered moment per active site (mu_B)
    energy_above_hull_ev: Optional[float] = None
    formula: Optional[str] = None
    material_id: Optional[str] = None
    spacegroup: Optional[str] = None
    exp_tc_k: Optional[float] = None
    input_mode: str = "Literature/DFT-Curated"
    notes: str = ""
    citations: List[str] = field(default_factory=list)


@dataclass
class CouplingBreakdown:
    """Stage 2: Energy decomposition & Pure-WvdM 4-Rule diagnostic breakdown."""

    xi_env_a: float                 # Half-de-Broglie beat-wave envelope radius (Angstrom)
    envelope_reach_ratio: float     # Rule 1: xi_env / d_active (>= 0.85 target)
    d_over_xi_inplane: float        # Geometric ratio d_xy / xi_env
    waveguide_trans_xy: float       # In-plane radiative transmission [0, 1]
    waveguide_trans_z: float        # Out-of-plane radiative transmission [0, 1]
    thermal_cavity_stability: float # Debye-Waller rigid-lattice cavity factor [0, 1]
    axis_pinning_boost: float       # Rule 3: SOC / coaxial spin-axis pinning factor
    coulomb_stealth_ratio: float    # Rule 4: V_Coulomb / J_ev (< 0.35 target)
    cdw_stability_factor: float     # Competing CDW / structural collapse penalty in (0, 1]
    cdw_risk_level: str
    scattering_loss_grade: str
    q_cavity_xy: float
    q_cavity_z_intra: float
    j_ev_xy_mev: float
    j_ev_z_intra_mev: float
    j_ev_z_inter_mev: float
    v_toroidal_mag_xy_mev: float
    v_toroidal_mag_z_mev: float
    v_coulomb_xy_mev: float
    v_coulomb_z_intra_mev: float
    superfluid_fraction_fs: float
    k_xy_mev: float
    k_z_intra_mev: float
    k_z_inter_mev: float
    wmri_score: float               # Coordination-weighted WvdM Microcavity Resonance Index
    pure_wvdm_rules_passed: int     # Count of the 4 native rules satisfied (0..4)
    pairing_symmetry: str
    pseudogap_t_star_k: float
    passes_prescreen: bool
    prescreen_reason: str


@dataclass
class SimulationResult:
    """Stage 3: 3D/Multilayer GPU Monte Carlo / Langevin phase-locking observables."""

    temps_k: np.ndarray
    order_param_r: np.ndarray
    helicity_site_mev: np.ndarray
    helicity_3d_ev_per_a: np.ndarray
    london_lambda_nm: np.ndarray
    predicted_tc_k: float
    tc_ci_low_k: float
    tc_ci_high_k: float
    zero_temp_gap_2delta_mev: float
    gap_to_tc_ratio: float
    lambda_ab0_nm: float            # Zero-temperature in-plane London depth lambda_ab(0) (nm)
    lambda_c0_nm: float             # Zero-temperature c-axis London depth lambda_c(0) (nm)
    anisotropy_gamma: float         # Penetration depth anisotropy lambda_c(0) / lambda_ab(0)
    phase_state: str
    elapsed_sec: float
    device_used: str

    @property
    def lambda_l0_nm(self) -> float:
        return self.lambda_ab0_nm


@dataclass
class DiagnosticReport:
    """Stage 4: Complete structured evaluation & actionable experimental guidance."""

    material: CrystalMicrocavityParams
    coupling: CouplingBreakdown
    simulation: SimulationResult
    experimental_recommendations: List[str] = field(default_factory=list)
    extra_metadata: Dict[str, str] = field(default_factory=dict)
