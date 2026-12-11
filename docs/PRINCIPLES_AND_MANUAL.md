# Theoretical Principles & Operations Manual (historical empirical model)

The equations below reproduce the calibrated v0.7.0 predictor. For the current superconductivity research, see the [input audit](PHYSICS_AUDIT.md), [La₂CuO₄ oxygen displacement calculation](LCO_BRIDGE.md) and [low-frequency response derivation](LOW_FREQUENCY.md).

> **Attribution Note**: This theoretical synthesis, numerical calibration, and software manual were developed with the assistance of **Gemini 4 Carbon** and **Gemini 4 Neon** from an initial human conceptual direction. ChatGPT (OpenAI) reviewed the model, implemented constrained calculations and validation fixes, and revised documentation.

---

## Part I: Multi-Scale Phenomenological Formulation

### 1.1 Physical Motivation & Mathematical Isomorphism
`wvdm-sc-predictor` investigates whether geometric and dielectric descriptors inspired by the **Williamson–van der Mark (1997)** toroidal photon soliton picture can serve as a compact, predictive heuristic for superconducting phase stiffness across disparate crystal families.

* **Heuristic Soliton Envelope Picture**: A conduction carrier with effective mass $m^*$ and Fermi energy $E_F$ is assigned an internal magnetic moment axis $\hat{\mathbf{n}}_i \in S^2$, a macroscopic condensate phase $\theta_i \in [0, 2\pi)$, and a standing-wave beat envelope half-wavelength:

$$\xi_{\text{env}} = \frac{\lambda_{dB}(k_F)}{2} = \frac{\pi \hbar}{\sqrt{2 m^* E_F}} \approx \frac{6.132\text{ \AA}}{\sqrt{(m^*/m_e)(E_F/\text{eV})}}$$

* **Isomorphism to 3D Anisotropic XY / Josephson Arrays**: Integrating out fast internal degrees of freedom yields an effective classical phase Hamiltonian on a 3D or alternating-multilayer lattice:

$$H_{\text{XY}} = -\sum_{\langle i,j \rangle_{xy}} K_{xy}^{(z_i)} \cos\!\left(\theta_i - \theta_j - A_{ij}\right) - \sum_{\langle i,j \rangle_z} K_z^{(z_i)} \cos\!\left(\theta_i - \theta_j - A_{ij}\right)$$

This macroscopic Hamiltonian is **strictly isomorphic** to the Lawrence–Doniach / 3D anisotropic XY phase-fluctuation model of superconductors (Emery & Kivelson, *Nature* **374**, 434 (1995)), ensuring that critical temperatures $T_c$, Berezinskii–Kosterlitz–Thouless (BKT) crossovers, and London penetration depths $\lambda_{ab}(0), \lambda_c(0)$ obey exact statistical-mechanical scaling.

---

### 1.2 Effective Pairing Kernel (`wvdm_sc/kernel.py`)

For two active conduction sites separated by distance $r$ (with short-range toroidal core regularization $r_{\text{core}} = 0.35\text{ \AA}$), the local pair energy combines three terms:

#### (1) Evanescent Microcavity Phase-Locking Attraction $J_{\text{ev}}$
$$J_{\text{ev}}(r) = \alpha_{\text{WvdM}} \, \hbar \omega_{dB} \, Q_{\text{cavity}} \, \exp\!\left(-\frac{r}{\xi_{\text{dir}}}\right), \qquad \hbar \omega_{dB} = \frac{E_F}{1 + E_F / 1.8\text{ eV}}$$

where the retardation-saturated beat window $\hbar\omega_{dB}$ prevents unphysical divergence in wide-band simple metals, and the microcavity enhancement factor is:

$$Q_{\text{cavity}} = \left(\frac{\epsilon_\infty^{\text{dir}}}{4.0}\right)^{0.60} (1 + \eta_m \chi_m) \, \mathcal{T}_{\text{wg}}(\phi_{\text{bond}}) \, \mathcal{F}_{\text{DW}}(\Theta_{\text{bond}}) \, \mathcal{A}_{\text{pin}}(\text{SOC})$$

* **Lorentzian Waveguide Bending Loss**: $\mathcal{T}_{\text{wg}}(\phi) = \frac{\cos^4(\pi - \phi)}{1 + 28 \sin^2(\pi - \phi)}$, yielding $\mathcal{T}_{\text{wg}}(180^\circ) = 1.0$, $\mathcal{T}_{\text{wg}}(168^\circ) \approx 0.43$ (e.g., tilted octahedral *Amam* $\text{La}_3\text{Ni}_2\text{O}_7$), and $\mathcal{T}_{\text{wg}}(120^\circ) < 0.003$ (unbridged FCC close-packed metals such as $\text{Cu}$ and $\text{Au}$).
* **Bond Debye–Waller Thermal Cavity Factor**: $\mathcal{F}_{\text{DW}}(\Theta_{\text{bond}}) = \exp(-26\text{ K} / \Theta_{\text{bond}})$, capturing thermal cavity-wall jitter smoothly without imposing an acoustic Debye cutoff that would falsely penalize heavy high-SOC atoms ($\text{Bi, Sb, Te}$).
* **Spin-Axis Pinning Factor**: $\mathcal{A}_{\text{pin}} = 1 + 0.30 S_{\text{SOC}} + \delta_{\text{coaxial}}$, representing rotational entropy reduction when spin–orbit coupling or coaxial aromatic rings pin $\hat{\mathbf{n}}_i$.
* **Single Global Energy Scale**: $\alpha_{\text{WvdM}} = 0.00755$, locked once on $\text{YBa}_2\text{Cu}_3\text{O}_7$ ($T_c = 93.0\text{ K}$).

#### (2) Toroidal Magnetic Dipole / Flux-Closure Term $V_{\text{Toroidal-Mag}}$
$$|V_{\text{Toroidal-Mag}}(r)| = \mathcal{G}_{\text{mag}} \frac{\mu_0 (1 + \chi_m) \mu_B^2}{4\pi (r^2 + r_{\text{core}}^2)^{3/2}}, \qquad \frac{\mu_0 \mu_B^2}{4\pi} = 5.384 \times 10^{-5}\text{ eV}\cdot\text{\AA}^3$$

Though small in magnitude ($10^{-3}\text{--}10^{-2}\text{ meV}$), its sign breaks spin degeneracy to select antiparallel co-planar singlets ($S=0$, $\mathcal{G}_{\text{mag}}=1$) vs. coaxial 1D triplets ($S=1$, $\mathcal{G}_{\text{mag}}=2$).

#### (3) Dual-Mode Screened & Retarded Coulomb Repulsion $V_{\text{Coulomb}}^{\text{renorm}}$
$$V_{\text{Coulomb}}^{\text{renorm}}(r) = \frac{1}{\mathcal{R}_{\text{ret}}} \frac{e^2}{4\pi \epsilon_0 \epsilon_{\text{stat,eff}} \sqrt{r^2 + r_{\text{core}}^2}} \exp(-q_{TF} r) + V_{\text{Mott}}(r, m^*)$$

* **Dual-Mode Polar Screening**: $\epsilon_{\text{stat,eff}} = \max(\epsilon_\infty, \sqrt{\epsilon_\infty \epsilon_0})$ allows incipient ferroelectrics / polar metals ($\epsilon_0 \gg \epsilon_\infty$) to screen static longitudinal repulsion without damping high-frequency transverse evanescent coupling.
* **Correlated Orbital Penalty**: Short-range Hubbard–Mott repulsion $V_{\text{Mott}} \propto \max(m^*/m_e - 1.02, 0)$ acts only on heavy correlated $d/f$ bands and vanishes in light $sp^2$ covalent rings and polar $p$-bands.

#### (4) Competing-Phase (CDW / $E_{\text{hull}}$) & Ferromagnetic / $4f$ Pair-Breaking Guards
* **Ferromagnetic & Open-Shell $4f$ Abrikosov–Gor'kov Guard**: Bulk 3D/2D ferromagnetic spin polarization ($M \ge 0.65\,\mu_B$/site, e.g., BCC $\text{Fe}$) or open-shell $4f$ local-moment lanthanides ($\text{Ce..Tm}$, often hidden inside DFT $4f$-core pseudopotentials) collapse the singlet dark-state spin projection $\mathcal{P}(\hat{\mathbf{n}}_i, \hat{\mathbf{n}}_j) = \frac{1 - \hat{\mathbf{n}}_i \cdot \hat{\mathbf{n}}_j}{2} \to 0$ and are automatically rejected.
* **CDW & Hull Stability**: Candidates with large dimensionless coupling relative to bond stiffness $\Theta_{\text{bond}}$ or elevated energy above the convex hull ($E_{\text{hull}} > 35\text{--}100\text{ meV/atom}$) receive a competing-phase reduction factor $\mathcal{C}_{\text{CDW}} \in (0, 1]$ and diagnostic risk flag.
* **Single-Pair $T^*$ vs. Bulk Stiffness $K_{\text{eff}}$**: Local pair binding $E_{\text{pair}} = \mathcal{C}_{\text{CDW}} \max(J_{\text{ev}} + |V_{\text{Toroidal-Mag}}| - V_{\text{Coulomb}}^{\text{renorm}}, 0)$ defines the pseudogap / pair-formation scale $k_B T^* \approx 0.65 E_{\text{pair}}$, whereas macroscopic XY bond stiffness is weighted by the Emery–Kivelson correlation factor and per-site carrier occupancy $n_{\text{occ}}$:

$$K_{\text{eff}} = f_s \, n_{\text{occ}} \, E_{\text{pair}}, \qquad f_s = \frac{E_F}{E_F + 0.18 (m^*/m_e)}$$

---

## Part II: Four Native Screening Rules & Coordination-Weighted WMRI

1. **Rule 1 (Envelope Reach)**: $\xi_{\text{env}} / d_{\text{active}} \ge 0.85$
2. **Rule 2 (High-$Q$ Cavity)**: $\max(\epsilon_{xy}, \epsilon_{z,\text{intra}}) \ge 12.0$ and $\max(\mathcal{T}_{xy}, \mathcal{T}_z) \ge 0.55$
3. **Rule 3 (Axis Pinning)**: Bilayer mirror symmetry ($n_p \ge 2$), coaxial ring stacking, 3D cage connectivity, or strong SOC ($S_{\text{SOC}} \ge 0.35$)
4. **Rule 4 (Coulomb Stealth)**: $V_{\text{Coulomb}}^{\text{renorm}} / J_{\text{ev}} < 0.35$

The **WvdM Microcavity Resonance Index (`WMRI`)** weights net stiffness by effective 3D/multilayer coordination ($Z_{\text{tot}} = 12$ in 3D clathrates such as $\text{LaH}_{10}$; layer-weighted dimer locking in quasi-2D stacks), ensuring monotonic alignment with simulated $T_c$:
* `WMRI < 0.8`: Normal metal or non-percolating local fluctuation ($T_c < 5\text{ K}$)
* `0.8 <= WMRI < 2.0`: Low- to medium-$T_c$ regime ($5\text{--}55\text{ K}$)
* `2.0 <= WMRI < 4.5`: Liquid-nitrogen high-$T_c$ regime ($75\text{--}150\text{ K}$)
* `WMRI >= 4.5`: Ultra-high-$T_c$ clathrate / engineered ENZ heterostructure regime ($> 200\text{ K}$)

---

## Part III: GPU Parallel-Tempering Helicity Solver (`wvdm_sc/simulator.py`)

### 3.1 Multilayer Lattice Topology
On an $L_x \times L_y \times L_z$ periodic grid:
* Along $z$, intra-unit-cell bonds carry $K_{z,\text{intra}}$ while spacer-block bonds carry weak Josephson coupling $K_{z,\text{inter}}$.
* For trilayers and higher ($n_p \ge 3$, e.g., `Hg-1223`), outer planes adjacent to charge reservoirs carry weight $1.0$, whereas electrostatically screened inner planes carry weight $0.52$.

### 3.2 Sampling & Observables
* **Default Engine (`pt_mc`)**: Alternates bipartite checkerboard microcanonical over-relaxation ($\theta_i' = (2\phi_{\text{loc}} - \theta_i) \bmod 2\pi$, exact energy conservation) with checkerboard Metropolis sweeps and parallel-tempering swaps every 5 sweeps.
* **Sheet & 3D Helicity Modulus**:

$$\Upsilon_{xy}^{\text{site}}(T) = \frac{1}{2 N_{\text{sites}}} \sum_{\mu \in \{x,y\}} \left[ \left\langle \sum_{\langle i,j \rangle \parallel \hat{\mu}} K_{ij} \cos\Delta\theta_{ij} \right\rangle - \frac{1}{k_B T} \left\langle \left( \sum_{\langle i,j \rangle \parallel \hat{\mu}} K_{ij} \sin\Delta\theta_{ij} \right)^2 \right\rangle \right]$$

* **Unified 2D-BKT $\leftrightarrow$ 3D-XY Transition Criterion**: Using simulated intra-multilayer coherence $C_{z,\text{intra}}(T) = \langle \cos\Delta\theta_{z,\text{intra}} \rangle$, the cluster stiffness ratio $\Upsilon_{\text{cluster}}^{\text{2D}}(T) / (k_B T)$ uses a heuristic crossover between the 2D Nelson–Kosterlitz BKT jump ($\frac{2}{\pi} \approx 0.6366$ as $K_{z,\text{series}} \to 0$) and a finite-size 3D isotropic XY reference amplitude ($\rho_s^* / L_{xy} = 0.516 / L_{xy}$, reproducing $k_B T_c / J = 2.2018$).
* **Dual-Axis London Penetration Depths**:

$$\lambda_{ab}(0) = \sqrt{\frac{\hbar^2}{4 \mu_0 e^2 \Upsilon_{ab}^{\text{3D}}(0)}}, \qquad \lambda_c(0) = \sqrt{\frac{\hbar^2}{4 \mu_0 e^2 \Upsilon_c^{\text{3D}}(0)}}, \qquad \frac{\hbar^2}{4\mu_0 e^2} = 53.802\text{ eV}\cdot\text{nm}^2/\text{\AA}$$

---

## Part IV: Step-by-Step Operations Guide

### 4.1 Running Offline Verification & Custom CIF Files
```bash
# Full automated test + benchmark + CIF suite
python verify_all.py

# Unit tests only
pytest tests/ -v

# Predict from one or more CIF / POSCAR files with Mode-B Monte Carlo Uncertainty Quantification
wvdm-sc predict --uncertainty --cif examples/cifs/03_YBa2Cu3O7_bilayer_cuprate.cif

# Run 6-Fold Leave-One-Family-Out (LOFO) cross-validation and parameter collinearity audit
wvdm-sc lofo
wvdm-sc sensitivity

# Run 20-material locked-code pure-CIF (Mode B) adversarial blind stress test
wvdm-sc blind-cif
```

### 4.2 Live Materials Project Screening
```bash
export MP_API_KEY="your_mp_api_key"

# Fetch specific MP entries (auto-merges MP DFPT dielectric tensors when available)
wvdm-sc predict --mp-ids mp-30 mp-763 mp-20311 mp-20674

# Element-agnostic non-Cu/Ni/Fe discovery across all 3 Pure-WvdM archetypes
wvdm-sc screen --target all --exclude-cu-ni-fe --limit 8

# Target-specific scans
wvdm-sc screen --target polar   --exclude-cu-ni-fe --limit 5
wvdm-sc screen --target coaxial --exclude-cu-ni-fe --limit 5
wvdm-sc screen --target soc     --exclude-cu-ni-fe --limit 5
```

### 4.3 Python API Example
```python
from wvdm_sc.feature_extractor import extract_from_file
from wvdm_sc.kernel import WvdMPairingKernel
from wvdm_sc.report import build_diagnostic_report, format_markdown_report
from wvdm_sc.simulator import WvdMPhaseLockingSimulator

params = extract_from_file("examples/cifs/05_LaOBiS2_polar_cavity.cif")
kernel = WvdMPairingKernel()
sim = WvdMPhaseLockingSimulator()

coupling = kernel.evaluate(params)
result = sim.simulate(params, coupling, grid_size=(24, 24, 12))
print(format_markdown_report(build_diagnostic_report(params, coupling, result)))
```
