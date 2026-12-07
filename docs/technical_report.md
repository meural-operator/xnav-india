# XNAV-India: Autonomous Relativistic X-Ray Pulsar Navigation for LEO, Cislunar & Interplanetary Spacecraft

---

## Executive Summary

**XNAV-India** is an autonomous X-ray Pulsar Navigation (XNAV) engine that converts timestamped X-ray photon arrivals from rotation-powered neutron stars into three-dimensional spacecraft position, velocity, and onboard clock calibration without Global Navigation Satellite Systems (GNSS / NavIC) or ground-station Deep Space Network (DSN / IDSN) uplink. The system is validated end-to-end with **strict zero-orbit-file isolation** on real archival **ISRO AstroSat** flight telemetry in Low Earth Orbit (LEO) across two distinct X-ray instruments—the **Large Area Xenon Proportional Counter (LAXPC)** and the **Cadmium Zinc Telluride Imager (CZTI)**—and across **200 strictly causal, randomized three-dimensional deep-space Monte Carlo trials** spanning LEO, cislunar, Sun–Earth L1, and interplanetary Mars trajectories under physically wrapped millisecond pulsar (MSP) phases (`1.558–151.582 ms`).

| Verification Domain | Dataset / Mission Regime | Blind Cold-Start Prior | Verified Navigation Performance | Physical / Reference Benchmark |
| :--- | :--- | :--- | :--- | :--- |
| **Real Flight Telemetry (Soft/Medium X-Ray)** | AstroSat Crab LAXPC (`ObsID 9000000252`, `25.81M` photons, `2.02 hr`) | `500 km` position, `50 m/s` velocity, **zero `.orb` access** | **`1.16 km`** Radial RMS (**`15.38 km`** 3D RMS, blind re-fold + Photon MLE); **`2.28 km`** Radial RMS (strict synthetic template); $\Delta a = +0.52\text{ km}$ (`0.0074%`) | **`14.1 µs`** post-fit Time-of-Arrival (TOA) RMS vs **`12.5 µs`** Cramér–Rao Lower Bound (CRLB); **`42.2×`** phase-coherence snap |
| **Lost-in-Space Flight Stress** | AstroSat Crab LAXPC (`ObsID 9000000252`, `1.25` orbits) | **`1,000 km`** position, **`80 m/s`** velocity, zero `.orb` access | **`6.01 km`** Radial RMS (**`166×`** radial compression), `40.64 km` 3D RMS (`19.48 km` Best 3D) | **`13.4 µs`** post-fit TOA RMS (`3.80 s` solve time); $\Delta a = -1.67\text{ km}$ (`0.024%`) |
| **Cross-Instrument Hard X-Ray Flight** | AstroSat Crab CZTI (`ObsID 9000002432`, `20–100 keV`, `2.22M` photons) | `500 km` position, `50 m/s` velocity (`976 cm²` coded mask, zero `.orb`) | **`66.87 km`** Radial RMS (`99.57 km` Best 3D, `154.15 km` 3D RMS, synthetic blind); $\Delta a = +0.75\text{ km}$ (`0.011%`), $\Delta i = +0.166^\circ$ | **`228.6 µs`** post-fit TOA RMS vs **`214.7 µs`** CRLB (**`1.06×`** photon shot-noise limit; `170.7 µs` empirical blind) |
| **Independent Ground-Truth Audit** | Standalone binary FITS `.orb` parser + Jodrell Bank ephemeris (`crab2.txt`) | Zero shared solver code | Radial RMS agreement **`0.0001–0.0007 km`** (`10–70 cm`); genuinely blind spin frequency $f_0$: **`+2.88` to `-4.65 ppb`** (LAXPC) / **`+22.24` to `+25.49 ppb`** (CZTI) | Matches official ISRO `.orb` telemetry and radio ephemerides to sub-meter radial precision and parts-per-billion spin frequency |
| **200-Trial Strictly Causal Monte Carlo** | `4 × 50` randomized 3D arcs (`LEO`, `Lunar`, `Aditya-L1`, `Mars`) | `500–2,500 km` 3D error, **`0 µs`** clock prior, zero double-counting | **`200/200` (`100.0%`)** integer-cycle lock; Final 3D Medians: **`6.89, 11.55, 9.96, 6.66 km`** | Clock bias error $|\Delta b_c|$ Medians **`5.0–6.3 µs`**; **`450/450`** post-acquisition `15σ` spikes rejected (`0` false positives) |
| **50-Seed Mars MC SWaP Aperture Cliff** | Closed-loop Mars cruise (`50 → 6,000 cm²`, `60 min` dwells, `350` MC trials) | `2,500 km` 3D error, `1,200 µs` unsynchronized OCXO | Quantifies Barankin cycle-slip cliff below **`200 cm²`** (`74%` lock at `50 cm²`, `94%` at `100 cm²`); **`100%`** lock across `200–6,000 cm²` (**`18.73 → 4.01 km`**) | Tracks $1/\sqrt{A_{\mathrm{eff}}}$ photon limit (`6.66 km` at `1,800 cm²`, `4.01 km` at `6,000 cm²`, `1.37 km` Best 3D) |

---

## 1. Mission Problem & Operational Motivation

Spacecraft operating beyond Geostationary Orbit—including cislunar transfers (**Chandrayaan**), Sun–Earth L1 halo missions (**Aditya-L1**, `1.5 million km`), interplanetary Mars cruises (**Mangalyaan**, `> 1.2 AU`), and future outer-solar-system missions—depend on Earth-based Deep Space Network (DSN / IDSN) radiometric tracking. Ground-based radiometric navigation encounters four physical and operational bottlenecks as deep-space traffic scales:

1. **Round-Trip Light-Time Latency & Solar Conjunction Blackouts:** At Mars distances (`1.25–2.6 AU`), two-way coherent Doppler and ranging incur `21–43 min` round-trip light-time delays and suffer multi-week communication blackouts during solar superior conjunction when coronal plasma corrupts S/X/Ka-band carrier phase.
2. **Range-Dependent Link Decay & Plane-of-Sky Drift:** Two-way radar return power falls as $R^{-4}$ (and transponder ranging as $R^{-2}$), while a constant `50 nrad` Delta-Differential One-Way Ranging (Delta-DOR) angular uncertainty translates into transverse position error that grows linearly with geocentric range (`7.5 km` at `1 AU`; `75 km` at `10 AU`).
3. **Ground-Antenna Congestion:** Simultaneous lunar, L1, Venus, and Mars spacecraft compete for finite `32 m` IDSN ground-station tracking passes during trajectory correction maneuvers and orbit insertion windows.
4. **Onboard Oscillator Drift:** Without regular two-way ground time transfer, a space-qualified Oven-Controlled Crystal Oscillator (OCXO) drifting at `10–30 ppb` accumulates **`0.86–2.59 ms` (`259–777 km` of equivalent range error) per day**.

**Why Rotation-Powered X-Ray Pulsars Overcome These Bottlenecks:** Millisecond pulsars (MSPs) such as `PSR B1937+21` ($P = 1.558\text{ ms}$, $|\dot{P}| \sim 10^{-19}\text{ s}\,\text{s}^{-1}$) and `PSR J0437-4715` ($P = 5.757\text{ ms}$) act as natural celestial atomic clocks, exhibiting fractional rotational stability ($\sigma_z \sim 10^{-14}\text{--}10^{-15}$ over months to years) while radiating pulsed keV X-rays free of the interstellar plasma dispersion that perturbs radio timing. Because galactic pulsars lie at kiloparsec distances, their wavefronts are planar across the Solar System: **navigation precision is independent of heliocentric distance**, delivering sub-`10 km` 3D positioning at Mars or outer planets just as in Earth orbit.

India has already flown two high-precision X-ray timing instruments aboard **AstroSat** (launched September 2015): **LAXPC** (`~6,000 cm²` collecting area across `3–80 keV`, `10 µs` time-tag resolution) and **CZTI** (`976 cm²` hard X-ray coded-aperture mask across `20–100 keV`, `20 µs` resolution). Validating XNAV algorithms directly on archival AstroSat flight telemetry anchors the deep-space autonomy architecture in real spacecraft timing hardware, Earth occultation gaps, and relativistic ephemeris reduction.

---

## 2. Relativistic Physics, Ground-Truth Isolation & Mathematical Formulation

### 2.1 Strict Zero-`.orb` Ground-Truth Isolation

A known pitfall in archival XNAV demonstrations is *ephemeris leakage*: inadvertently consulting the spacecraft's auxiliary orbit file (`.orb`) during barycentric photon folding, pulse-template construction, spin-frequency refinement, or filter initialization. XNAV-India enforces an absolute processing air-gap across **every** flight mode: Pass 1 always begins from geocentered photons ($\mathbf{r}_{\mathrm{sc}} = \mathbf{0}$), an external radio pulsar ephemeris (official Jodrell Bank `crab2.txt`), and a canonical analytical pulse template; in blind empirical self-template mode, Pass 2 constructs its empirical pulse profile solely by barycentering photons along **Pass 1's blind solved trajectory**, and spin-frequency verification measures $f_0$ strictly from photons barycentered with the **final converged blind trajectory**. The withheld `.orb` file is accessed exclusively for post-convergence residual scoring (and perturbed benchmark initialization when no explicit state vector is supplied):

```mermaid
flowchart LR
    subgraph FlightInputs["Raw Flight Telemetry Inputs"]
        EVT["AstroSat Event FITS (.evt)"]
        EPH["JPL DE405 Planetary Ephemeris"]
        CAT["External Radio Ephemeris (Jodrell Bank / .par)"]
    end

    subgraph BlindNavigation["Blind Autonomous XNAV Solver (Zero .orb Access)"]
        BARY["Geocentered Barycentric Reduction"]
        TOA["Pass-1 Analytical Folding & Sub-Orbit TOAs"]
        ACQ["Integer-Cycle Acquisition / Batch OD"]
        FILT["Pass-2 Blind Re-Folding / Causal 8-State UKF"]
    end

    subgraph PostHocAudit["Withheld Verification Air-Gap"]
        ORB["Withheld ISRO Auxiliary Orbit (.orb)"]
        SCR["RTN, 3D, Keplerian & Blind f0 Audit"]
    end

    EVT --> BARY
    EPH --> BARY
    CAT --> TOA
    BARY --> TOA
    TOA --> ACQ
    ACQ --> FILT
    FILT -->|"Converged Blind Trajectory"| SCR
    ORB -.->|"Accessed Only After Convergence"| SCR
```

### 2.2 Relativistic Barycentric Timing & Modulo-Wrapped Observables

Defining the onboard clock correction state $b_c(t) \triangleq t_{\mathrm{true}} - t_{\mathrm{sc}}$ (so positive $b_c$ means true time leads the spacecraft clock) and applying the geocentered Solar System Barycenter (SSB) transformation using the JPL DE405 planetary ephemeris separates known planetary timing delays from the unknown spacecraft state:

$$
t_{\mathrm{SSB}} = t_{\mathrm{sc}} + \underbrace{\frac{\mathbf{r}_{\oplus}(t)\cdot\hat{\mathbf{n}}_i}{c} + \Delta t_{\mathrm{E},\oplus}(t) + \Delta t_{\mathrm{S},\odot}(t)}_{\text{Known Geocentric DE405 Terms}} + \underbrace{\frac{\mathbf{r}_{\mathrm{sc}}(t)\cdot\hat{\mathbf{n}}_i}{c} + \frac{\mathbf{r}_{\mathrm{sc}}(t)\cdot\mathbf{v}_{\oplus}(t)}{c^2} + b_c(t)}_{\text{Unknown Spacecraft Timing Observable}} \tag{1}
$$

where $\mathbf{r}_{\oplus}(t)$ and $\mathbf{v}_{\oplus}(t)$ are the SSB-to-Earth position and velocity vectors from DE405, $\hat{\mathbf{n}}_i = [\cos\delta_i\cos\alpha_i,\, \cos\delta_i\sin\alpha_i,\, \sin\delta_i]^\top$ is the International Celestial Reference System (ICRS) unit line-of-sight vector to pulsar $i$ at right ascension $\alpha_i$ and declination $\delta_i$, $c = 299{,}792.458\text{ km}\,\text{s}^{-1}$ is the speed of light, $\Delta t_{\mathrm{E},\oplus}$ is the relativistic Einstein time-dilation integral ($\mathrm{TDB} - \mathrm{TT}$), and $\Delta t_{\mathrm{S},\odot} = +(2\mu_\odot/c^3)\ln[1 + \hat{\mathbf{n}}_i\cdot\mathbf{r}_{\odot,\oplus}/\|\mathbf{r}_{\odot,\oplus}\|]$ is the first-order solar gravitational Shapiro correction (negative near solar conjunction where $\hat{\mathbf{n}}_i\cdot\hat{\mathbf{r}}_{\odot,\oplus} \to -1$, properly subtracting the gravitational propagation delay; for eccentric heliocentric cruises spanning `1.0–1.5 AU`, the omitted radial scale factor $\ln(\|\mathbf{r}_{\odot,\mathrm{sc}}\|/\text{1 AU})$ varies by $\le 4\,\mu\text{s} \approx 1.2\text{ km}$).

Because a pulsar emits periodic pulses rather than absolute range codes, folding photons over a dwell interval $[t_k - T_{\mathrm{dwell}}/2,\, t_k + T_{\mathrm{dwell}}/2]$ against the rotational Taylor ephemeris $\phi_i(t) = \phi_{i,0} + f_{0,i}(t - t_0) + \tfrac{1}{2}\dot{f}_{0,i}(t - t_0)^2 + \tfrac{1}{6}\ddot{f}_{0,i}(t - t_0)^3$ evaluated at instantaneous spin frequency $f_{\mathrm{inst},i}(t_k)$ yields a **modulo-wrapped** timing observable bounded within $[-P_i/2,\, +P_i/2)$, paired with a local orbital Doppler measurement $d_{i,k} = (\mathbf{v}_{\mathrm{sc}}(t_k)\cdot\hat{\mathbf{n}}_i)/c + \dot{b}_c(t_k) + \eta_{i,k}$ and governed by the non-homogeneous Poisson Cramér–Rao Lower Bound (CRLB):

$$
z_{i,k} = \operatorname{wrap}_{P_i}\!\left(\frac{\mathbf{r}_{\mathrm{sc}}(t_k)\cdot\hat{\mathbf{n}}_i}{c} + \frac{\mathbf{r}_{\mathrm{sc}}(t_k)\cdot\mathbf{v}_{\oplus}(t_k)}{c^2} + b_c(t_k) + \varepsilon_{i,k}\right), \qquad \sigma_{\mathrm{TOA},\mathrm{CRLB},i} = \frac{P_i}{\sqrt{A_{\mathrm{eff}}\,T_{\mathrm{dwell}}}\;\sqrt{\displaystyle\int_0^1 \frac{[r_s\,p_i'(\varphi)]^2}{r_b + r_s\,p_i(\varphi)}\,\mathrm{d}\varphi}} \tag{2}
$$

where $P_i = 1/f_{\mathrm{inst},i}$ is the instantaneous pulsar spin period ($\mathrm{s}$), $\operatorname{wrap}_{P_i}(\tau) \triangleq \tau - P_i\lfloor\tau/P_i + 1/2\rfloor \in [-P_i/2, +P_i/2)$, $A_{\mathrm{eff}}$ is the detector effective area ($\mathrm{cm}^2$), $T_{\mathrm{dwell}}$ is the dwell duration ($\mathrm{s}$), $r_s$ and $r_b$ are the pulsed source and total background (unpulsed + diffuse) photon fluxes ($\mathrm{photons}\,\mathrm{cm}^{-2}\,\text{s}^{-1}$), and $p_i(\varphi)$ is the unit-mean normalized pulse profile on $\varphi \in [0, 1)$. Sub-bin Times of Arrival (TOAs) are extracted via frequency-domain Taylor (1992) Fast Fourier Transform (FFT) cross-correlation with optional unbinned photon maximum-likelihood estimation (Photon MLE).

### 2.3 Orbital Dynamics, Causal Integer-Cycle Acquisition & Sequential Estimation

Across both Earth-orbiting and interplanetary missions, the navigation engine propagates an 8-dimensional state vector $\mathbf{x}(t) = [\mathbf{r}_{\mathrm{sc}}^\top,\, \mathbf{v}_{\mathrm{sc}}^\top,\, b_c,\, \dot{b}_c]^\top \in \mathbb{R}^8$ via fourth-order Runge–Kutta (`RK4`) integration tailored to each dynamical regime:

$$
\frac{\mathrm{d}}{\mathrm{d}t}\begin{bmatrix}\mathbf{r}_{\mathrm{sc}} \\ \mathbf{v}_{\mathrm{sc}} \\ b_c \\ \dot{b}_c\end{bmatrix} = \begin{bmatrix}\mathbf{v}_{\mathrm{sc}} \\ -\dfrac{\mu_0}{\|\mathbf{r}_{\mathrm{sc}}\|^3}\mathbf{r}_{\mathrm{sc}} + \mathbf{a}_{J_2,J_3,J_4}(\mathbf{r}_{\mathrm{sc}}) + \mathbf{a}_{\mathrm{drag}}(\mathbf{r}_{\mathrm{sc}},\mathbf{v}_{\mathrm{sc}}) + \displaystyle\sum_{q \in \mathcal{B}} \mu_q\!\left(\frac{\mathbf{r}_q - \mathbf{r}_{\mathrm{sc}}}{\|\mathbf{r}_q - \mathbf{r}_{\mathrm{sc}}\|^3} - \frac{\mathbf{r}_q}{\|\mathbf{r}_q\|^3}\right) \\ \dot{b}_c \\ 0\end{bmatrix} + \mathbf{w}(t) \tag{3}
$$

where the active force terms match each orbital regime:
- **LEO (`AstroSat`):** Earth two-body ($\mu_\oplus = 3.986004418\times 10^{14}\text{ m}^3\,\text{s}^{-2}$), verified zonal gravity harmonics ($J_2 = 1.08262668\times 10^{-3}$, $J_3 = -2.53265648\times 10^{-6}$, $J_4 = -1.61962159\times 10^{-6}$, independently verified against central finite-difference $\nabla U$ to $< 10^{-7}$), and upper-atmosphere exponential drag ($\mathbf{a}_{\mathrm{drag}} = -\frac{1}{2}\rho(h) B_c \|\mathbf{v}_{\mathrm{sc}}\|\mathbf{v}_{\mathrm{sc}}$ for $120 < h < 900\text{ km}$); third-body set $\mathcal{B} = \emptyset$.
- **Cislunar (`Chandrayaan`):** Earth two-body + $J_2\text{--}J_4$ + analytical lunar third-body perturbation ($\mathcal{B} = \{\mathrm{Moon}\}$, $\mu_{\mathrm{Moon}} = 4.9048695\times 10^{12}\text{ m}^3\,\text{s}^{-2}$).
- **Heliocentric (`Aditya-L1`, `Mangalyaan Mars`):** Solar two-body ($\mu_\odot = 1.32712440018\times 10^{20}\text{ m}^3\,\text{s}^{-2}$) + analytical Earth third-body perturbation ($\mathcal{B} = \{\oplus\}$; $\mathbf{a}_{J_2\text{--}J_4} = \mathbf{a}_{\mathrm{drag}} = \mathbf{0}$).

**Strictly Causal Millisecond Integer-Cycle Acquisition & Tracking:** For fast MSPs (`PSR B1937+21`, $P = 1.558\text{ ms} \implies cP/2 = \pm 233.5\text{ km}$), a `2,500 km` blind position prior combined with an unsynchronized `1,200 µs` (`360 km`) clock offset spans multiple wrapped phase cycles. XNAV-India resolves the integer cycle causally over an opening acquisition window (`2` constellation sweeps = `14` dwells / `6.75 hr` in Cislunar; `3` sweeps = `21` dwells / `1.71 hr` in multi-pulsar LEO; `4` sweeps = `28` dwells = `18.3 hr` at Aditya-L1 and `27.5 hr` at Mars) before handing off to a strictly causal sequential filter with **zero data double-counting**:

1. **9-Branch Anti-Aliasing Velocity & Clock-Drift Lock:** Differencing nominal-subtracted timing residuals across consecutive visits to the same pulsar cancels static position and clock offsets, isolating $(\mathbf{g}_{i,2}^\top\Delta\mathbf{v} + c\Delta\dot{b}_c)\Delta t_i = c\,\operatorname{wrap}_{P_i}[(z_{i,2} - z_{i,2}^{\mathrm{nom}}) - (z_{i,1} - z_{i,1}^{\mathrm{nom}})] + n_{v,i}cP_i$. Pass 1 locks long-wavelength velocity axes (`B1509-58` and `Crab` plus Doppler), and Pass 2 evaluates all $3\times 3 = 9$ joint integer-velocity branches $n_v \in \{-1, 0, +1\}^2$ across the medium-period MSP pair **`PSR J0437-4715` ($5.76\text{ ms}$) × `PSR J0030+0451` ($4.87\text{ ms}$)** via Huber Iteratively Reweighted Least Squares (IRLS), followed by full-constellation refinement.
2. **Dimensionally Normalized Sharp-Basis Integer-Cycle Lattice Search:** Excluding broad/noisy `PSR B1509-58` ($\sigma_{\mathrm{LOS}} = 40.2\text{ km}$ at `3,600 s`) from the exact $4\times 4$ matrix inversion to prevent GDOP noise amplification across fast-MSP half-cycles, the solver forms a sharp $4\times 4$ lattice basis $\mathbf{H}_4$ from the four longest-period sharp pulsars—**`(Crab, J0437-4715, J0030+0451, B1821-24)`** in the 7-pulsar constellation—while reserving `PSR B1509-58` ($\pm 22{,}721\text{ km}$), `PSR J0218+4232`, and `PSR B1937+21` as overdetermined verifiers. Each integer hypothesis $\mathbf{N} \in \mathbb{Z}^4$ within the `6,500 km` ball undergoes joint 7-pulsar weighted least-squares (WLS) refinement and nonlinear `RK4` Levenberg–Marquardt (LM) verification:

$$
\Delta\mathbf{y}(\mathbf{N}) = \begin{bmatrix}\Delta\mathbf{r}_{\mathrm{sc}} \\ c\,\Delta b_c\end{bmatrix} = \mathbf{H}_4^{-1}\bigl(\Delta\boldsymbol{\rho}_4 + c\,\mathbf{P}_4\mathbf{N}\bigr), \qquad \chi^2_{\mathrm{WLS}}(\mathbf{N}) = \min_{\Delta\mathbf{y}}\sum_{i=1}^{7}\left(\frac{\operatorname{wrap}_{cP_i}\!\bigl(\Delta\rho_i - \mathbf{h}_i^\top\Delta\mathbf{y}\bigr)}{\sigma_{\rho,i}}\right)^{\!2} \tag{4}
$$

where $\mathbf{h}_i = [\mathbf{g}_i^\top,\, +1]^\top$ (with dimensionless state-transition gradient $\mathbf{g}_i \approx \hat{\mathbf{n}}_i$) maintains $O(1)$ numerical conditioning, avoiding the $c^2 \approx 9\times 10^{16}$ ill-conditioning of unscaled SI normal equations.

3. **Strictly Causal Positive-Weight UKF Time Update + Linearized 2D Measurement Update & Fault Gating:** Upon completion of the acquisition window at $t_{\mathrm{acq}}$, the solved acquisition state and its $2\times$-inflated $8\times 8$ Fisher covariance are propagated forward from $t_0$ to $t_{\mathrm{acq}}$ via the 17-point positive-weight Julier–Uhlmann unscented transform ($\kappa = 2.0, \alpha = 1.0 \implies W_0 = 0.20, W_{1\dots 16} = 0.05 > 0$, guaranteeing positive-definite predicted covariance). For every subsequent dwell $k \ge n_{\mathrm{acq}}$ (**strictly causal; zero re-filtering of acquisition data**), sigma points propagate through nonlinear `RK4` dynamics augmented with discrete white-noise acceleration and exact coupled two-state clock process noise $Q_{\mathrm{clk}}(\Delta t)$ (including $\frac{1}{3}q_{\dot b}^2\Delta t^3$ and $\frac{1}{2}q_{\dot b}^2\Delta t^2$ bias–drift cross-terms), followed by a Joseph-stabilized 2D linearized measurement update over $\boldsymbol{\nu}_k = [\operatorname{wrap}_{P_i}(z_k - \hat{z}_{k|k-1}),\; d_k - \hat{d}_{k|k-1}]^\top$ gated by a 2-DOF Mahalanobis $\chi^2$ test:

$$
\mathbf{S}_k = \mathbf{H}_k \mathbf{P}_{k|k-1} \mathbf{H}_k^\top + \mathbf{R}_k, \qquad d_M^2 = \boldsymbol{\nu}_k^\top \mathbf{S}_k^{-1} \boldsymbol{\nu}_k > \gamma_{\chi^2} \implies \text{Reject Epoch } k \;\;(\mathbf{x}_{k|k} = \mathbf{x}_{k|k-1},\; \mathbf{P}_{k|k} = \mathbf{P}_{k|k-1}) \tag{5}
$$

with $\gamma_{\chi^2} = 25.0$ in multi-pulsar deep-space operation ($p = 3.7\times 10^{-6}$ for 2-DOF $\chi^2$; $\gamma_{\chi^2} = 36.0$ on single-pulsar flight telemetry). On single-pulsar LEO flight arcs (`LAXPC` and `CZTI`), **blind orbit-aided iterative re-folding** removes both linear orbital Doppler (`1,508 µs` uncompensated smear across `60 s` at `7.53 km/s`) and residual quadratic orbital acceleration curvature (`12.1 µs` peak-to-peak across `60 s`, `109 µs` across `180 s`) per photon before final non-double-counted batch LM convergence (with curvature subtraction flagged so midpoint curvature is never double-counted in the observation model).

---

## 3. Real Flight Validation on ISRO AstroSat (`LAXPC` & `CZTI`)

### 3.1 Primary Flight Proof: AstroSat Crab LAXPC (`ObsID 9000000252`, `25.81M` Photons)

XNAV-India is evaluated first on archival flight telemetry from **AstroSat Orbit 01509 (`ObsID 9000000252`, January 2016)** targeting the Crab Pulsar (`PSR B0531+21`, $P = 33.718\text{ ms}$) across `7,261.1 s` (`121.0 min`, `1.25` LEO orbits, `25,806,727` photons across LAXPC10/20/30, interrupted by two `~35 min` Earth occultation gaps). Initialized blindly **`500 km` in 3D position and `50 m/s` in velocity** from the withheld `AstroSat.orb` truth—with **100% zero `.orb` access** during barycentering, pulse-template construction, re-folding, and spin-frequency measurement—the solver extracts `52` consecutive `60 s` sub-orbit TOAs and converges in **`3.8–5.7 s`**.

![Figure 1: Real ISRO AstroSat Crab LAXPC Flight Orbit Recovery](../assets/report_fig1_flight_laxpc.png)
*Figure 1 — Real AstroSat Crab LAXPC (`ObsID 9000000252`) 100% zero-`.orb` blind orbit recovery ([full resolution](../assets/report_fig1_flight_laxpc.png)).*

**Figure 1** establishes photon-only orbit recovery (blind iterative re-folding + unbinned Photon MLE) across four time-aligned diagnostics:
- **`42.2×` Phase-Coherence Compression Across True Occultation Gaps (`Figure 1a → 1b`):** Plotted on an undistorted uniform elapsed-time grid matching the two `~35 min` Earth occultations, geocentered folding ($\mathbf{r}_{\mathrm{sc}} = \mathbf{0}$) exhibits a strongly curved **`±22.40 ms` (`±6,716 km`)** full orbital Roemer S-wave (`-8.1` to `+20.0 ms` visible outside occultation; circular dispersion $\sigma_\phi = 0.322\text{ cyc}$, Rayleigh coherence $R = 0.129$). Applying the zero-`.orb` blind XNAV trajectory aligns both the main pulse and interpulse into sharp vertical columns across the full `2 hr` observation ($\sigma_\phi = 0.0076\text{ cyc}$, $R = 0.9989$).
- **`1.16 km` Radial & `15.38 km` 3D Lock Across Occultations (`Figure 1c`):** The solved spacecraft Roemer delay (dashed blue) tracks the withheld ISRO `.orb` curve (solid black) seamlessly across both `~35 min` Earth occultation blackouts via `RK4` $J_2\text{--}J_4$ + atmospheric drag propagation, recovering semi-major axis to **`a = 7,026.07 km` (`Δa = +0.52 km` / `0.0074%`)** and period to **`ΔT = +0.65 s`**.
- **Quantum Cramér–Rao Timing Efficiency (`Figure 1d`):** Post-fit timing residuals achieve **`14.1 µs` RMS** across all `52` slices (`0` outliers rejected) against a median theoretical photon Cramér–Rao bound of **`12.5 µs`** (`1.13×` quantum limit; `13.3 µs` / `1.06×` CRLB in pure FFT blind self-template mode), confirming that the timing chain operates near the physical photon shot-noise and `10 µs` instrument-clock floor.

### 3.2 Lost-in-Space Stress Sweep, Ablations & Cross-Instrument Hard X-Ray Proof (`CZTI`)

To test cold-start robustness, isolate each algorithmic contributor under uniform zero-`.orb` conditions, and verify detector portability, **Figure 2** evaluates: (a) a Lost-in-Space initial perturbation sweep from `50 km` to **`1,000 km`** (`80 m/s`), (b) five controlled zero-`.orb` pipeline ablations at `500 km` blind start, and (c–d) cross-instrument validation on **AstroSat CZTI (`ObsID 9000002432`, October 2018)** in hard X-rays (`20–100 keV`, `2,223,659` photons across `11,053.0 s` / `3.07 hr` / `1.89` orbits on a `976 cm²` CdZnTe coded-aperture mask).

![Figure 2: Flight Stress Sweep, Ablations & Cross-Instrument CZTI Validation](../assets/report_fig2_robustness_czti.png)
*Figure 2 — Zero-`.orb` Lost-in-Space stress sweep, controlled pipeline ablations, and cross-instrument hard X-ray CZTI validation ([full resolution](../assets/report_fig2_robustness_czti.png)).*

| Flight Experiment / Solver Configuration (All Zero `.orb` Access) | Instrument & ObsID | Blind Cold-Start Prior | Radial RMS (`km`) | Line-of-Sight RMS (`km`) | 3D RMS (`km`) | Best 3D (`km`) | Post-Fit TOA (`µs`) | Median CRLB (`µs`) | Blind $f_0$ vs JB (`ppb`) | Runtime (`s`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Blind Re-Fold + Unbinned Photon MLE (DE405)** | LAXPC `9000000252` | `500 km / 50 m/s` | **`1.16`** | **`4.73`** | **`15.38`** | **`11.99`** | `14.1` | `12.5` | `-4.65` | `5.66` |
| **Strict Synthetic-Template Blind (DE405)** | LAXPC `9000000252` | `500 km / 50 m/s` | **`2.28`** | **`6.71`** | `24.81` | `16.56` | `15.1` | `17.6` | **`+2.88`** | `4.04` |
| **Single-Pass Only (No Re-Folding, DE405)** | LAXPC `9000000252` | `500 km / 50 m/s` | `2.37` | `5.70` | `24.61` | `16.41` | `14.9` | `17.6` | **`+1.78`** | `4.10` |
| **Blind Self-Template Re-Fold (FFT, DE405)** | LAXPC `9000000252` | `500 km / 50 m/s` | `6.05` | `20.30` | `31.45` | `14.59` | **`13.3`** | `12.5` | `+5.92` | `4.03` |
| **Analytical SSB Fallback (No DE405)** | LAXPC `9000000252` | `500 km / 50 m/s` | `6.50` | `22.87` | `35.36` | `16.33` | `13.5` | `12.4` | `+6.64` | **`3.78`** |
| **1,000 km Lost-in-Space Stress (`166×` Compression)** | LAXPC `9000000252` | **`1,000 km / 80 m/s`** | **`6.01`** | `20.13` | `40.64` | `19.48` | `13.4` | `12.5` | `+5.74` | `3.80` |
| **Standalone State Initialization (No `.orb` File)** | LAXPC `9000000252` | `~500 km` (no truth file) | *(Withheld)* | *(Withheld)* | $a = 7023.85\text{ km}$ | *(Withheld)* | `13.4` | `12.5` | `+5.88` | `3.86` |
| **CZTI Hard X-Ray Strict Synthetic Blind (`20–100 keV`)** | CZTI `9000002432` | `500 km / 50 m/s` | **`66.87`** | **`126.85`** | **`154.15`** | **`99.57`** | `228.6` | `214.7` | `+25.49` | `2.33` |
| **CZTI Hard X-Ray Blind Self-Template (`20–100 keV`)** | CZTI `9000002432` | `500 km / 50 m/s` | `70.97` | `144.81` | `169.77` | `105.85` | **`170.7`** | `134.7` | **`+22.24`** | **`2.27`** |

Three engineering findings stand out from **Figure 2**:
1. **Unbinned Photon MLE + Curvature-Free Blind Re-Folding Delivers `1.16 km` Radial & `15.38 km` 3D RMS:** Combining Pass-2 blind orbit-aided re-folding (which eliminates both linear Doppler smear and quadratic curvature bias per photon without double-counting) with unbinned Photon-MLE phase refinement cuts radial error to **`1.16 km`** (`431×` compression from `500 km`), LOS error to **`4.73 km`**, and 3D RMS to **`15.38 km`**, while maintaining sub-`5 ppb` blind spin-frequency accuracy.
2. **Invariance Across `50 → 1,000 km` Cold Starts (`166×` Radial Compression):** Across a `20×` increase in blind initialization error (`50 → 1,000 km`, `10 → 80 m/s`), converged radial RMS remains flat at **`5.98–6.16 km`** with **`13.3–13.4 µs`** post-fit TOA RMS and zero cycle slips.
3. **Hard X-Ray Coded-Mask Detectors (`CZTI`) Recover Semi-Major Axis to `0.0054–0.011%`:** Despite `6×` smaller aperture than LAXPC and high `20–100 keV` background (`~11.6×` fewer photons), zero-`.orb` blind CZTI recovers AstroSat's semi-major axis to **`7,026.02 km` (`Δa = +0.38 km`, `0.0054%`)** in self-template mode and **`7,026.39 km` (`Δa = +0.75 km`, `0.011%`)** in synthetic blind mode, reaching **`228.6 µs` vs `214.7 µs` CRLB (`1.06×` quantum limit)** and **`170.7 µs` vs `134.7 µs` CRLB (`1.27×`)** empirically.

---

## 4. Astrodynamics Observability & Constellation Lattice Geometry

### 4.1 Single-Pulsar RTN Rank Deficiency vs Multi-Pulsar Isotropic Lock

Why does a `2 hr` single-pulsar arc on AstroSat LAXPC lock radial altitude tightly (**`1.16–2.28 km`**) while leaving a **`12.8–21.3 km` cross-track error** (`15.38–24.81 km` 3D RMS)? Orbital mechanics explains this directly (**Figure 3a**):
- Over `1.25` orbits, the Roemer observable $z(t) = [\mathbf{r}_{\mathrm{sc}}(t)\cdot\hat{\mathbf{n}}_{\mathrm{Crab}}]/c + b_c$ measures both orbital projection amplitude $A_R = (a/c)\sqrt{1 - (\hat{\mathbf{h}}\cdot\hat{\mathbf{n}}_{\mathrm{Crab}})^2}$ and orbital mean motion $n = \sqrt{\mu_\oplus / a^3}$. Kepler's third law couples period $T = 2\pi/n$ directly to semi-major axis $a$ and radial altitude $r$, tightly constraining the **Radial (`R`)** axis (`2.28 km` in strict synthetic blind mode, `1.16 km` with Photon MLE) and **Line-of-Sight** projection (`4.73–6.71 km`).
- Rotating the orbital plane rigidly about the single line-of-sight vector $\hat{\mathbf{n}}_{\mathrm{Crab}}$, however, leaves $\mathbf{r}_{\mathrm{sc}}(t)\cdot\hat{\mathbf{n}}_{\mathrm{Crab}}$ invariant to first order. Only Earth's $J_2$ nodal precession ($\dot{\Omega}_{J_2} \approx -7.06^\circ/\text{day}$, rotating AstroSat's orbital plane by just `0.60°` in `2.02 hr`) weakly breaks this symmetry—explaining why single-Crab LEO demonstrations such as Insight-HXMT required **5 continuous days (`120 hr`, `~35°` of precession)** to reach `10 km (3σ)` 3D accuracy, whereas observing $\ge 4$ non-coplanar pulsars eliminates the cross-track null-space immediately within a **`4.08 hr`** arc (`6.89 km` causal median 3D error in **Figure 3a**).

![Figure 3: Astrodynamics RTN Observability & 7-Pulsar SEXTANT Sky Geometry](../assets/report_fig3_astrodynamics_constellation.png)
*Figure 3 — Single-pulsar Radial–Transverse–Normal (RTN) observability (zero-`.orb` strict synthetic blind) compared with 7-pulsar isotropic sky geometry ([full resolution](../assets/report_fig3_astrodynamics_constellation.png)).*

### 4.2 Resolving the `5,384 km` 6-Pulsar Integer-Cycle Lattice Near-Resonance

Because millisecond pulsars wrap every `1.56–5.76 ms` (spatial half-wavelengths of `234–863 km`), blind cold-start ambiguity resolution across a `2,500 km` interplanetary uncertainty volume is governed by four-dimensional integer-lattice geometry. Exhaustive enumeration of all integer-cycle hypotheses inside a `6,500 km` ball (for `3,600 s`, `1,800 cm²` single-dwell CRLBs) on the 6-pulsar hybrid constellation (`PSR B1509-58`, `PSR B0531+21`, `PSR J0437-4715`, `PSR B1821-24`, `PSR J0218+4232`, and `PSR B1937+21`) exposes an intrinsic geometric near-resonance (**Figure 5d**):
- Generating the sharp $4\times 4$ lattice from `(Crab, J0437-4715, B1821-24, J0218+4232)`, the integer-cycle shift $\mathbf{N} = (0, \pm 2, 0, \pm 1)$ produces the WLS-refined 4D alias displacement **$\Delta\mathbf{r} = \pm[+4{,}356.4,\, +1{,}253.5,\, -2{,}904.8]^\top\text{ km}$ ($\|\Delta\mathbf{r}\| = 5{,}384.0\text{ km}$)** paired with clock offset **$c\Delta b_c = \mp 513.9\text{ km}$ (`∓1.714 ms`)**. Across all 6 pulsars simultaneously, this false alias yields residuals of `±16.7 km` (`0.41σ`) on `B1509-58`, `±0.03 km` on `Crab`, `±7.6 km` (`0.72σ`) on `J0437-4715`, `∓0.69 km` on `B1821-24`, `∓6.2 km` (`0.83σ`) on `J0218+4232`, and `±0.73 km` (`0.35σ`) on `B1937+21`, resulting in a joint 6-pulsar residual of **$\chi^2_{\mathrm{WLS},6} = 1.61$ (`1.27σ`)**—indistinguishable from Gaussian photon noise.
- **Geometric Resolution (`PSR J0030+0451`):** Incorporating NASA SEXTANT's fifth primary millisecond pulsar, **`PSR J0030+0451`** ($P = 4.865\text{ ms}$, $\lambda = cP = 1{,}458.6\text{ km}$, $\alpha = 7.614^\circ$, $\delta = +4.861^\circ$, emerald marker in **Figure 3b**), introduces an orthogonal equatorial baseline. At the `5,384.0 km` 6-pulsar resonance, `PSR J0030+0451` incurs a `452.2 km` (`22.7σ`) discrepancy, raising its joint 7-pulsar residual from $\chi^2_6 = 1.61$ to **$\chi^2_7 = 768.5$ (`27.7σ`)**! Across the entire `6,500 km` ball, the globally closest surviving 7-pulsar alias sits at `4,218.9 km` with single-dwell $\chi^2_7 = 54.75$ (`7.4σ`), which across the 4-sweep Mars/L1 acquisition window rises to **`4 × 54.75 = 219.0` (`14.8σ` separation)** while delivering an all-sky **`3D PDOP = 1.263`** and **`4D GDOP = 1.683`**.

---

## 5. Strictly Causal Deep-Space Autonomy & 200-Trial Monte Carlo Verification

### 5.1 Deterministic Multi-Mission Trajectories & Zero-Ground-Sync Clock Calibration

Evaluating the 7-pulsar hybrid constellation on a `1,800 cm²` focusing X-ray concentrator under `100%` modulo-wrapped pulsar phases, complete ground-station blackout, **`0 µs`** initial clock knowledge (against `350–1,200 µs` true OCXO offsets and `12–30 ppb` drifts), **strictly causal acquisition-to-UKF handoff** (zero data double-counting), and `2–3` injected **`15σ` cosmic-ray timing spikes** during post-acquisition UKF tracking yields the trajectories shown in **Figure 4**:

![Figure 4: Strictly Causal Deep-Space Deterministic Trajectories & Zero-Sync Clock Recovery](../assets/report_fig4_deepspace_deterministic.png)
*Figure 4 — Strictly causal blind acquisition and sequential 8-state UKF tracking with zero-ground-sync clock recovery across four Indian mission regimes ([full resolution](../assets/report_fig4_deepspace_deterministic.png)).*

- **Mangalyaan Mars Cruise (`1.22 AU`, `11.3 min` 1-way light time, `63.0 hr` total arc, `Figure 4a`):** Starting from a **`2,500 km`**, `30 m/s` blind prior, blind integer-cycle acquisition locks the cycle at $t_{\mathrm{acq}} = 27.5\text{ hr}$ (`28` dwells, `6.90 km` handoff error), and the causal sequential 8-state UKF tracks `35` subsequent `60 min` dwells—rejecting **`3/3`** `15σ` spikes with `0/35` $3\sigma$ covariance violations—to **`8.94 km` Final 3D** (**`0.79 km` Best 3D**, **`0.12 m/s` Velocity RMS**).
- **Aditya-L1 Halo Transfer (`1.5 million km`, `32.7 hr` arc, `Figure 4b`):** Compresses a **`1,500 km`**, `20 m/s` blind prior to `22.77 km` at $t_{\mathrm{acq}} = 18.3\text{ hr}$, after which the causal UKF (`21` dwells) converges to **`1.88 km` Final 3D** (**`0.95 km` Best 3D**, **`0.43 m/s` Velocity RMS**, `2/2` spikes rejected, `0/21` $3\sigma$ violations).
- **AstroSat 7-Pulsar LEO (`4.08 hr`) & Chandrayaan Cislunar (`24.5 hr`, `Figure 4c`):** Causal 7-pulsar LEO (`500 km / 40 m/s` init, $t_{\mathrm{acq}} = 1.71\text{ hr}$) eliminates single-pulsar cross-track rank deficiency, reaching **`3.88 km` Final 3D** (`2.71 km` Best 3D, `2/2` spikes gated; `4.58 km` clean with `0` false rejections). Chandrayaan Earth–Moon 3-body transfer (`1,200 km / 25 m/s` init, $t_{\mathrm{acq}} = 6.75\text{ hr}$) attains **`5.74 km` Best 3D** (`29.71 km` final epoch under strong cislunar 3-body gravity gradients, `0.52 m/s` Velocity RMS, `2/2` spikes gated).
- **Autonomous Zero-Ground-Sync Clock Calibration (`Figure 4d`):** Starting from a **`0 µs` / `0 ppb`** prior during the `0–27.5 hr` blind acquisition window, causal handoff locks onto the drifting onboard Mars OCXO (`1,200 µs + 30 ppb`, surpassing `7,950 µs` at `62.5 hr`) and tracks it to **$|\Delta b_c| = 7.88\,\mu\text{s}$** (`30.01 / 30 ppb` on Mars; **`0.01 µs`** in LEO; **`2.28 µs`** at Aditya-L1; **`21.38 µs`** on Chandrayaan).

### 5.2 200-Trial (`4 × 50`-Seed) Strictly Causal Randomized 3D Monte Carlo Verification

To quantify cold-start statistical reliability without single-seed bias, we executed **200 strictly causal randomized 3D Monte Carlo trials** (`50` independent seeds per mission), uniformly sampling initial 3D position-error directions on $S^2$, initial 3D velocity-error vectors, and independent photon TOA noise realizations (**Figure 5**).

![Figure 5: 200-Trial Strictly Causal Monte Carlo Verification & Lattice Alias Spectrum](../assets/report_fig5_monte_carlo_200.png)
*Figure 5 — 200-trial strictly causal randomized 3D Monte Carlo verification and verified integer-cycle lattice alias spectrum ([full resolution](../assets/report_fig5_monte_carlo_200.png)).*

| Mission Regime (`50` Randomized 3D Seeds Each) | Arc & Dwell (`Acq + UKF`) | Blind 3D Init | Cycle-Lock Rate | Acquisition Handoff Median (`km`) | Final 3D Median (`km`) | Final 3D `P90 / P95 / Max` (`km`) | Best 3D Median (`km`) | Velocity RMS Median (`m/s`) | Clock Error $|\Delta b_c|$ Median (`µs`) | `15σ` Spikes Rejected |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **AstroSat 7-Pulsar LEO** | `4.08 hr` (`21 + 28 × 5m`) | `500 km / 40 m/s` | **`50 / 50` (`100.0%`)** | `12.46` | **`6.89`** | `11.70 / 15.12 / 17.96` | **`3.07`** | `10.77` | **`6.3`** | **`100 / 100`** |
| **Chandrayaan Cislunar 3-Body** | `24.5 hr` (`14 + 35 × 30m`) | `1,200 km / 25 m/s` | **`50 / 50` (`100.0%`)** | `17.98` | **`11.55`** | `27.46 / 36.07 / 44.97` | **`2.97`** | `0.77` | **`6.0`** | **`100 / 100`** |
| **Aditya-L1 Halo (`1.5M km`)** | `32.7 hr` (`28 + 21 × 40m`) | `1,500 km / 20 m/s` | **`50 / 50` (`100.0%`)** | `13.44` | **`9.96`** | `22.54 / 23.13 / 32.99` | **`3.02`** | `0.28` | **`5.0`** | **`100 / 100`** |
| **Mangalyaan Mars (`1.22 AU`)** | `63.0 hr` (`28 + 35 × 60m`) | `2,500 km / 30 m/s` | **`50 / 50` (`100.0%`)** | **`10.19`** | **`6.66`** | `18.13 / 21.13 / 30.52` | **`1.82`** | **`0.13`** | **`5.3`** | **`150 / 150`** |
| **Combined 4-Mission Campaign** | `4.1–63.0 hr` (Causal) | `500–2,500 km` | **`200 / 200` (`100.0%`)** | `10.2–18.0` | **`6.7–11.6`** | `194/200 < 30 km` (`97.0%`) | **`1.8–3.1`** | `0.13–10.8` | **`5.0–6.3`** | **`450 / 450` (`0` false)** |

**Figure 5(d)** plots the directly computed integer-lattice alias spectrum (`3,600 s`, `1,800 cm²`) explaining this **`100.0%` (`200/200`)** lock reliability: without `PSR J0030+0451`, the `5,384 km` alias sits inside the noise-confusion zone ($\chi^2_6 = 1.61$); with `PSR J0030+0451`, that alias jumps to $\chi^2_7 = 768.5$ (`27.7σ`), leaving a clean noise-free margin up to the closest 7-pulsar alias at `4,219 km` ($\chi^2_7 = 54.7$ single-dwell, `219.0` / `14.8σ` across 4 sweeps), yielding **`376×` median position compression** on Mars (`2,500 km → 6.66 km`) and **`0.13 m/s`** median velocity accuracy.

---

## 6. Independent Ground-Truth Audit, International Benchmarks & Hardware SWaP Sizing

### 6.1 Independent Verification Against Raw Flight Orbit Files & Radio Ephemerides

To independently verify coordinate frames, SI unit conversions, and ephemeris interpolation with zero shared solver code, solved zero-`.orb` flight trajectories were audited using a standalone binary FITS `BINTABLE` parser reading the official AstroSat `.orb` files directly, while **genuinely blind** Crab spin frequencies (measured post-convergence solely on photons barycentered with the blind solved orbit) were cross-checked against the official **Jodrell Bank Monthly Crab Ephemeris (`crab2.txt`)** (**Figure 6a**):
- **Sub-Meter Independent Radial Scorer Agreement:** Across both `AstroSat.orb` (`7,721` rows, LAXPC) and `AS1C04_007T02_9000002432czt_level1.orb` (`11,057` rows, CZTI), the independent binary parser matches internal Radial RMS to **`0.0001–0.0007 km` (`10–70 cm`)** and CZTI LOS RMS to **`0.0003 km` (`30 cm`)** (LAXPC LOS differs by `40–47 m` purely from linear vs cubic interpolation across the `1 s` `.orb` grid).
- **Official ISRO Keplerian Element Recovery (`ObsID 9000000252`):** Against official `.orb` elements ($a = 7{,}025.55\text{ km}$, $h = 646.86\text{ km}$, $i = 6.040^\circ$, $T = 97.674\text{ min}$), zero-`.orb` blind Photon-MLE XNAV-India recovers $a = 7{,}026.07\text{ km}$ (**$\Delta a = +0.52\text{ km}$ / `0.0074%`**), $h = 645.24\text{ km}$ (**$\Delta h = -1.62\text{ km}$**), $i = 6.121^\circ$ ($\Delta i = +0.081^\circ$), and $T = 97.685\text{ min}$ (**$\Delta T = +0.65\text{ s}$ / `0.011%`**). Strict synthetic-template blind mode achieves $a = 7{,}024.42\text{ km}$ ($\Delta a = -1.13\text{ km}$ / `0.016%`).
- **Genuinely Blind Parts-Per-Billion Spin Frequency Verification:** Interpolating the official Jodrell Bank `crab2.txt` ephemeris at `MJD 57395.04830` (Jan 2016 LAXPC) gives $f_{0,\mathrm{JB}} = 29.65805891\text{ Hz}$ vs XNAV-India's blind-orbit measurement of $29.65805900\text{ Hz}$ (**`+2.88 ppb`**, synthetic blind) and $29.65805877\text{ Hz}$ (**`-4.65 ppb`**, Photon MLE); at `MJD 58405.43267` (Oct 2018 CZTI), $f_{0,\mathrm{JB}} = 29.62585777\text{ Hz}$ vs $29.62585843\text{ Hz}$ (**`+22.24 ppb`**, empirical blind) and $29.62585853\text{ Hz}$ (**`+25.49 ppb`**, synthetic blind).

![Figure 6: Independent Ground-Truth Audit, Space-Agency Benchmarks & 50-Seed MC SWaP Cliff](../assets/report_fig6_benchmarks_swap.png)
*Figure 6 — Independent ground-truth audit, international flight benchmarks, 50-seed Mars MC aperture sizing cliff, and exact `3,600 s` 7-pulsar quantum timing budget ([full resolution](../assets/report_fig6_benchmarks_swap.png)).*

### 6.2 Benchmarking Against Published International Flight Demonstrations

**Figure 6(b)** places XNAV-India's real AstroSat flight results and simulated causal multi-pulsar medians alongside landmark peer-reviewed XNAV flight demonstrations (explicitly distinguishing statistical definitions—$3\sigma$ bounds vs $1\sigma$ RMS/medians, and real flight vs simulated multi-pulsar arcs):

| Mission / Space Agency | Flight Payload & Collecting Area | Beacons & Arc Duration | Published / Verified Accuracy | Key Comparative Assessment |
| :--- | :--- | :--- | :--- | :--- |
| **NASA NICER / SEXTANT** *(Mitchell et al. 2018; Winternitz et al. 2018)* | ISS X-ray concentrator (`52` active silicon drift detectors, `~1,900 cm²`, `0.2–12 keV`, `100 ns` GPS truth) | `5` MSPs (`J0437`, `J0030`, `B1821`, `J0218`, `B1937`) over **`7.5–48 hr`** | **`< 10 km`** RSS in `7.5 hr`; **`~5 km`** settled (`~1 km` best point fixes) | XNAV-India adopts the same `5` MSPs plus `2` young anchors to resolve `2,500 km` wrapped cold starts in simulation (`6.89 km` LEO in `4.08 hr`; `6.66 km` Mars in `63.0 hr`) |
| **China Insight-HXMT** *(Zheng et al. 2019, ApJS 244:1)* | LEO broadband `1–250 keV` (`~5,000+ cm²` combined HE/ME/LE) | **`1` Crab Pulsar** over **`120 hr` (`5 days`)** continuous | **`10 km` ($3\sigma$)** 3D position (`~3.3 km` $1\sigma$), `10 m/s` ($3\sigma$) velocity | Over a **`59×` shorter arc (`2.02 hr` vs `120 hr`)**, zero-`.orb` AstroSat LAXPC attains **`1.16 km` Radial RMS** (`15.38 km` 3D RMS due to the single-pulsar cross-track null-space) |
| **China Tiangong-2 POLAR** *(Zheng et al. 2017)* | Hard X-ray / gamma-ray burst polarimeter (`~200 cm²`) | **`1` Crab Pulsar** over **`31 days` (`744 hr`)** | **`~13 km`** 3D position | AstroSat CZTI (`976 cm²`, `20–100 keV`) reaches `66.9 km` Radial (`154.2 km` 3D RMS, $\Delta a = +0.75\text{ km}$) in **`3.07 hr`** (`1.06×` hard-X photon CRLB) |
| **XNAV-India (This Work)** | **Flight:** AstroSat LAXPC (`6,000 cm²`) & CZTI (`976 cm²`) · **Deep-Space Sim:** `1,800 cm²` | `1` Crab (`2.0–3.1 hr` flight) · `7`-Pulsar Hybrid (`4.1–63.0 hr` causal MC) | **Flight:** `1.16 km` Radial (`15.38 km` 3D RMS) · **Deep-Space Sim:** `6.66 km` Mars Median (`100%` lock) | Combines zero-`.orb` ISRO flight timing validation with strictly causal zero-ground-sync interplanetary integer-cycle autonomy |

### 6.3 50-Seed Mars Monte Carlo SWaP Aperture Sizing & Barankin Cliff

Sweeping detector effective area across seven spacecraft payload classes (`50 → 6,000 cm²`, `50` randomized 3D trials per aperture = `350` Mars MC runs, `2,500 km / 30 m/s` blind prior, `1,200 µs` unsynchronized OCXO, **`60 min` / `3,600 s`** per-pulsar dwells, **Figure 6c–d**) rigorously maps the Barankin integer-cycle reliability cliff invisible to unwrapped asymptotic CRLBs:

> [!WARNING]
> **Statistically Quantified Cold-Start Ambiguity Cliff Below `200 cm²` (`Figure 6c`):** On a `50 cm²` (3U CubeSat) aperture without ground clock synchronization, faint ambiguity-breaking MSPs such as `PSR J0030+0451` collect only `54` source photons per `60 min` dwell ($\sigma_{\mathrm{LOS}} = 119.6\text{ km}$), dropping 50-seed cycle-lock reliability to **`74.0%` (`37/50`)** with **`P95 = 18,990 km`** off-scale cycle slips. On a `100 cm²` (6U CubeSat, `108` source photons on `J0030`, $\sigma_{\mathrm{LOS}} = 84.6\text{ km}$), reliability remains incomplete at **`94.0%` (`47/50`)** (`P95 = 136.2 km`; even a `50 km` warm position handoff still requires synchronized clock knowledge to bypass blind cycle search). For **`100.0%` (`50/50`) standalone zero-sync deep-space lock**, the minimum viable aperture is **`200–300 cm²` (SmallSat/MicroSat concentrator)** (`18.73 km` at `200 cm²`, `15.40 km` at `300 cm²`), scaling smoothly along $1/\sqrt{A_{\mathrm{eff}}}$ through **`976 cm²` (`8.85 km`)**, **`1,800 cm²` SEXTANT-class (`6.66 km`, `1.82 km` Best 3D)**, and **`6,000 cm²` LAXPC-class (`4.01 km` Final, `1.37 km` Best 3D)**.

---

## 7. Physical Limitations, Modeling Assumptions & Flight Roadmap

Distinguishing algorithmic maturity from modeling simplifications and spacecraft-level engineering boundaries establishes an honest roadmap to flight deployment:

1. **Idealized Zero Force-Model Mismatch in Deep-Space Simulations:** In the synthetic multi-pulsar deep-space campaign (Section 5), truth generation and UKF propagation share the exact same dynamical model (`Eq. 3`) with instantaneous midpoint dwells (zero intra-dwell orbital smearing), zero boresight slewing dead-time between dwells, and white Gaussian photon noise (no intrinsic pulsar timing red noise, solar radiation pressure uncertainty, or thruster desaturation impulses). The `6.66–11.55 km` Monte Carlo medians therefore represent the **photon-noise and OCXO-drift floor** under known dynamics; real interplanetary missions require augmenting the 8-state filter with a ninth scalar **cannonball Solar Radiation Pressure state ($C_R A / m$)** and full multi-planet DE405/DE440 perturbations.
2. **Exclusion of Accreting Binary X-Ray Pulsars (`Cen X-3`, `Her X-1`):** Although bright in X-rays, accretion-powered binary pulsars exhibit stochastic accretion-torque spin-rate wander orders of magnitude larger than isolated rotation-powered MSPs and require coupled binary Keplerian Roemer demodulation ($a_x\sin i \approx 39.7\text{ lt-s}$ for `Cen X-3`). Operational autonomous XNAV constellations should restrict navigation beacons strictly to rotation-powered isolated or wide-binary MSPs and young anchors (**Figure 6d**), supplemented by an autonomous **young-pulsar glitch monitor** cross-checking Crab and `B1509-58` phases against the 5 ultra-stable MSPs to isolate sudden spin glitches ($\Delta f_0 / f_0 \sim 10^{-8}$).
3. **Boresight Slewing Duty Cycle vs Multi-Head X-Ray Concentrators:** AstroSat's `LAXPC` and `CZTI` are body-fixed to a single pointing axis. Deep-space sequential XNAV with a body-fixed detector incurs periodic spacecraft slews; dedicated interplanetary GNC should instead fly a **3-head or 4-head miniature Wolter-I or Lobster-eye X-ray concentrator pod** (`~12 kg`, `~18 W`, `300–1,000 cm²` combined effective area) capable of simultaneous multi-pulsar observation without disturbing high-gain antenna pointing.
4. **Embedded Flight-Processor Footprint:** The navigation core uses deterministic fixed-size $8\times 8$ linear algebra with an $O(1)$ memory footprint inside the causal 8-state UKF (`< 2 MB` RAM, `< 50 ms` per sequential measurement update), making it directly portable to radiation-hardened RTEMS, LEON4, or RISC-V flight computers.

---

### References
1. Antia, H. M., Yadav, J. S., Agrawal, P. C., et al. (2017). *Calibration of the Large Area X-Ray Proportional Counter (LAXPC) Instrument on board AstroSat*. Astrophysical Journal Supplement Series, 231, 10.
2. Basu, A., Bhattacharya, D., & Joshi, B. C. (2021). *Absolute Time Calibration of LAXPC Aboard AstroSat*. Journal of Astrophysics and Astronomy, 42, 61.
3. Basu, A., Joshi, B. C., Bhattacharya, D., et al. (2018). *Timing Offset Calibration of CZTI Instrument Aboard ASTROSAT*. Astronomy & Astrophysics, 617, A22.
4. Lyne, A. G., Pritchard, R. S., & Graham-Smith, F. (1993). *Monthly Ephemerides for the Crab Pulsar* (and ongoing Jodrell Bank `crab2.txt` archive). Monthly Notices of the Royal Astronomical Society, 265, 1003.
5. Mitchell, J. W., Winternitz, L. B., Hassouneh, M. A., et al. (2018). *SEXTANT X-Ray Pulsar Navigation Demonstration: Initial On-Orbit Results*. AAS Guidance, Navigation and Control Conference, Paper AAS 18-155.
6. Sheikh, S. I., Pines, D. J., Ray, P. S., et al. (2006). *Spacecraft Navigation Using X-Ray Pulsars*. AIAA Journal of Guidance, Control, and Dynamics, 29(1), 49–63.
7. Winternitz, L. B., Hassouneh, M. A., Mitchell, J. W., et al. (2018). *SEXTANT X-Ray Pulsar Navigation Demonstration: Additional On-Orbit Results*. AIAA SpaceOps Conference, Paper AIAA 2018-2538.
8. Zheng, S. J., Ge, M. Y., Han, D. W., et al. (2017). *Test of Pulsar Navigation with POLAR on TG-2 Space Lab*. Scientia Sinica Physica, Mechanica & Astronomica, 47, 099505.
9. Zheng, S. J., Zhang, S. N., Lu, F. J., et al. (2019). *In-Orbit Demonstration of X-Ray Pulsar Navigation with the Insight-HXMT Satellite*. Astrophysical Journal Supplement Series, 244, 1.
