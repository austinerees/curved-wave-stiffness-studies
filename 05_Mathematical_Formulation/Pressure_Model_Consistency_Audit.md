# Pre-Implementation Novelty Certification and Pressure-Model Consistency Audit

**Phase / Gate:** Phase 3 / Gate G3 (Tasks 1.1, 1.2, and 2.3)  
**Workspace Archive:** `D:\JNAMT\05_Mathematical_Formulation\Pressure_Model_Consistency_Audit.md`

---

## 1. Adversarial Pre-Implementation Audit Summary and Scope Corrections

Prior to implementing the MATLAB solver, a targeted audit of ship, offshore-platform, and wave-energy-converter (WEC) literature (2009–2026) was executed to test every preliminary assertion in Proposal 1. The following corrections and refinements are formally adopted:

1. **Prior Analytical Derivatives in WEC and Offshore Hydrodynamics:**
   - Analytical nonlinear Froude–Krylov (NLFK) force representations and state-space Jacobian linearizations **do exist** in the WEC literature for **axisymmetric solids of revolution and simple prismatic flaps** parameterized in cylindrical/analytic coordinates (Giorgi & Ringwood, 2017, 2018a `10.1016/j.oceaneng.2018.07.020`, 2018b `10.1007/s40722-017-0107-5`; Faedo et al., 2022 `10.1007/s11071-022-07530-3`), alongside exact still-water large-angle stiffness matrices for offshore cylindrical platforms (Al-Solihat & Nahon, 2015 `10.1115/1.4027718`) and small-amplitude upright third-order ship Taylor expansions (Neves & Rodríguez, 2009 `10.1016/j.apm.2008.08.002`).
   - Adaptive 3D panel clipping with Gauss and analytic panel pressure integration for ship motions and instantaneous roll restoring arms has also been developed (Du et al., 2009; Rodrigues & Guedes Soares, 2015, 2017; Wermbter & Abdel-Maksoud, 2024 `10.1007/s42241-024-0026-6`; Duan et al., 2026 `10.1016/j.oceaneng.2026.125080`).
   - **Refined Novelty Claim:** We explicitly reject any claim that all prior analytical stiffness formulations are restricted to still water. Our exact contribution is an **intrinsic, singularity-free 3D surface-and-contour analytical tangent stiffness operator on general non-axisymmetric ship hull surfaces**—unifying interior wave-slope/pressure-gradient derivatives, non-zero free-surface boundary-pressure Leibniz contour transport, and Schur-complement condensed free-trim roll stiffness ($d\mathbf{u}/d\phi$ and $K_{\phi\phi}^{\text{eff}}$)—coupled with curved-wave level-set sub-panel quadrature for systematic discrepancy attribution in nonlinear righting-arm manifolds and IMO SGISC assessments.

2. **Elimination of Unconditional Overclaims:**
   - Machine-precision ($10^{-14}$) derivative agreement applies strictly to **analytic fixed-branch subproblems**; nonsmooth mesh-topology transitions and curved-boundary quadrature carry finite discretization tolerances quantified via a 5-tier derivative verification hierarchy.
   - Quadratic Newton–Raphson convergence holds locally within smooth equilibrium basins, not across nonsmooth chine/deck/transom kinks where damped line-search globalization is required.
   - Published discrepancies between ABS (`NLOAD3D`) and CSI (`GHS`) in Marlantes, Kim & Hurt (2022 `10.3390/jmse10010041`) are treated as **multi-code benchmark spread** (particularly for dynamic PR Level 2 $C_2$, which also depends on hydrodynamic radiation/diffraction and damping models), never as purely hydrostatic error unless established by single-factor attribution.

---

## 2. Mathematical Consistency Audit of the Four Wave-Pressure Formulations

Let $(X,Y,Z)$ denote right-handed earth-fixed Cartesian coordinates with $Z=0$ at the mean still-water level (SWL), $Z$ positive upward, water depth $d$ (with deep-water limit $kd \to \infty$), wave phase $\psi(X,Y) = k(X\cos\chi + Y\sin\chi - x_c)$, wave number $k = 2\pi/\lambda$, amplitude $a = H/2$, and steepness $s = H/\lambda = ka/\pi$. The instantaneous undisturbed wave elevation is $Z = \eta(X,Y)$, defining the implicit level-set function:
$$h(\mathbf{X}) = \eta(X,Y) - Z, \qquad S_W(\mathbf{q}) = \{\mathbf{X}\in\partial\Omega_H(\mathbf{q}) : h(\mathbf{X}) \ge 0\}, \qquad \Gamma_\eta(\mathbf{q}) = \{\mathbf{X}\in\partial\Omega_H(\mathbf{q}) : h(\mathbf{X}) = 0\}.$$

### Model A — Calm-Water Hydrostatic Pressure ($p_0$)
- **Elevation & Pressure:** $\eta_0(X,Y) = 0$, $p_0(\mathbf{X}) = -\rho g Z$.
- **Gradient:** $\nabla p_0 = (0,\, 0,\, -\rho g)^T$.
- **Atmospheric Boundary Condition on $\Gamma_0$ ($Z=0$):** $p_0|_{\Gamma_0} = 0$ **identically**.
- **Moving-Boundary Transport Term:** Vanishes identically ($p_0|_{\Gamma_0} = 0$).

### Model B — Quasi-Static Curved-Wave-Head Pressure ($p_{\text{QS}}$)
- **Elevation & Pressure:** For any prescribed regular wave profile $\eta(X,Y)$ (linear harmonic $\eta_1 = a\cos\psi$ or nonlinear Stokes profile),
  $$p_{\text{QS}}(\mathbf{X}) = \rho g\bigl[\eta(X,Y) - Z\bigr].$$
- **Gradient:** $\nabla p_{\text{QS}}(\mathbf{X}) = \rho g\bigl(\partial_X\eta,\, \partial_Y\eta,\, -1\bigr)^T$.
- **Atmospheric Boundary Condition on $\Gamma_\eta$ ($Z=\eta$):** $p_{\text{QS}}|_{\Gamma_\eta} = 0$ **identically** to all orders.
- **Moving-Boundary Transport Term:** Vanishes identically ($p_{\text{QS}}|_{\Gamma_\eta} = 0$).
- **Physical Interpretation & Regulatory Alignment:** Represents hydrostatic head measured vertically from the local curved wave surface without dynamic orbital acceleration attenuation (no Smith effect). Notice that $\partial_X p_{\text{QS}} = \rho g \partial_X\eta$ and $\partial_Y p_{\text{QS}} = \rho g \partial_Y\eta$ naturally generate the Froude horizontal wave-slope buoyancy force components $-\rho g \iiint_{\Omega_W} \nabla_{XY}\eta\,dV$. This is the standard quasi-static wave-waterplane hydrostatic pressure implicit in conventional stability codes when replacing the flat waterplane by a wave profile (IMO `MSC.1/Circ.1627` / `1652` Level 2 Pure Loss and Parametric Roll $C_1$ hydrostatics).

### Model C1 — Unstretched Linear Airy Froude–Krylov Pressure ($p_{\text{FK,Airy}}$)
- **Elevation & Pressure:** $\eta_1(X,Y) = a\cos\psi$, and from linearized potential theory:
  $$p_{\text{FK,Airy}}(\mathbf{X}) = -\rho g Z + \rho g a \frac{\cosh k(Z+d)}{\cosh kd}\cos\psi \xrightarrow{kd\to\infty} -\rho g Z + \rho g \eta_1(X,Y) e^{k Z}.$$
- **Gradient (deep water):**
  $$\nabla p_{\text{FK,Airy}}(\mathbf{X}) = \rho g e^{k Z}\begin{bmatrix} \partial_X\eta_1 \\ \partial_Y\eta_1 \\ k\eta_1 \end{bmatrix} + \begin{bmatrix} 0 \\ 0 \\ -\rho g \end{bmatrix}.$$
- **Atmospheric Boundary Residual on $\Gamma_{\eta_1}$ ($Z=\eta_1$):**
  $$p_{\text{FK,Airy}}\big|_{Z=\eta_1} = \rho g \eta_1\bigl(e^{k\eta_1} - 1\bigr) = \rho g k \eta_1^2 + O(k^2\eta_1^3) \neq 0.$$
  As proven in Giorgi & Ringwood (2018b, Eq. 6), $p_{\text{FK,Airy}}$ satisfies $p=0$ only to $O(ka)$ because the dynamic free-surface boundary condition was linearized at $Z=0$; on wave crests ($\eta_1 > 0$), $p_{\text{FK,Airy}}|_{\Gamma_\eta} > 0$ overestimates surface pressure, whereas in troughs ($\eta_1 < 0$), $p_{\text{FK,Airy}}|_{\Gamma_\eta} > 0$ as well since $\eta_1(e^{k\eta_1}-1) > 0$ for all $\eta_1 \neq 0$!
- **Mandatory Consequence for Analytical Tangent Stiffness:** Because $p_{\text{FK,Airy}}|_{\Gamma_{\eta_1}} \neq 0$, **the Leibniz moving-boundary contour integral along $\Gamma_{\eta_1}$ does NOT vanish and MUST be retained** in the analytical Jacobian $\partial \mathbf{R}/\partial \mathbf{q}$. Omitting the boundary contour integral produces an $O(k^2 a^2)$ inconsistency between the force integral and its analytical derivative. No artificial pressure offset clipping is applied to $p_{\text{FK,Airy}}$ so its exact potential-flow Laplace consistency ($\nabla^2 p_{\text{FK,Airy}} = 0$) is preserved; instead, Model C2 (Wheeler stretching) is provided as a separate, explicitly labeled pressure model.

### Model C2 — Wheeler-Stretched Airy Froude–Krylov Pressure ($p_{\text{FK,Wh}}$)
- **Elevation & Pressure:** $\eta_1(X,Y) = a\cos\psi$, mapping $Z \mapsto Z' = d\frac{Z+d}{\eta_1+d} - d$ inside the dynamic factor (Wheeler, 1970; Giorgi & Ringwood, 2018b, Eq. 7), which in deep water ($d\to\infty$) yields $Z' = Z - \eta_1(X,Y) \le 0$ throughout $S_W$:
  $$p_{\text{FK,Wh}}(\mathbf{X}) = -\rho g Z + \rho g \eta_1(X,Y) e^{k(Z - \eta_1(X,Y))}.$$
- **Gradient (deep water):**
  $$\nabla p_{\text{FK,Wh}}(\mathbf{X}) = \rho g e^{k(Z-\eta_1)}\begin{bmatrix} (1 - k\eta_1)\partial_X\eta_1 \\ (1 - k\eta_1)\partial_Y\eta_1 \\ k\eta_1 \end{bmatrix} + \begin{bmatrix} 0 \\ 0 \\ -\rho g \end{bmatrix}.$$
- **Atmospheric Boundary Condition on $\Gamma_{\eta_1}$ ($Z=\eta_1$):**
  $$p_{\text{FK,Wh}}\big|_{Z=\eta_1} = -\rho g \eta_1 + \rho g \eta_1 e^0 = 0 \quad \textbf{identically}.$$
- **Moving-Boundary Transport Term:** Vanishes identically ($p_{\text{FK,Wh}}|_{\Gamma_{\eta_1}} = 0$), while retaining exponential Smith attenuation $e^{k(Z-\eta_1)}$ with depth below the instantaneous wave profile! Documented caveat: Wheeler stretching slightly perturbs $\nabla^2\varphi = 0$ in the interior fluid in exchange for exact atmospheric pressure consistency on $Z=\eta_1$.

### Model D — Second-Order Stokes Wave Elevation and Pressure ($p_{\text{St2}}$)
- **Elevation (deep water, zero mean level):**
  $$\eta_2(X,Y) = a\cos\psi + \frac{1}{2}k a^2 \cos(2\psi).$$
- **Consistent Second-Order Bernoulli Pressure (deep water):**
  In deep water, the second-order Stokes velocity potential $\varphi_2 = \frac{\omega a}{k} e^{kZ}\sin\psi$ has zero second-harmonic potential term ($A_{22}=0$ as $kd\to\infty$), while the quadratic kinetic-energy term $-\frac{1}{2}\rho|\nabla\varphi_1|^2 = -\frac{1}{2}\rho\omega^2 a^2 e^{2kZ} = -\frac{1}{2}\rho g k a^2 e^{2kZ}$ (with dispersion $\omega^2 = gk$ and Bernoulli constant $C_2 = +\frac{1}{2}\rho g k a^2$ absorbed or tracked consistently; wait—let us verify the exact dynamic free-surface boundary condition at $Z = \eta_2$!):
  Let us check $p$ at $Z = \eta_2 = a\cos\psi + \frac{1}{2}ka^2\cos(2\psi)$:
  $$-\frac{\partial\varphi_1}{\partial t} - g Z - \frac{1}{2}|\nabla\varphi_1|^2 = g a e^{k\eta_2}\cos\psi - g\left(a\cos\psi + \frac{1}{2}ka^2\cos 2\psi\right) - \frac{1}{2}g k a^2 e^{2k\eta_2}.$$
  Expanding $e^{k\eta_2} = 1 + ka\cos\psi + O(k^2 a^2)$ and $e^{2k\eta_2} = 1 + O(ka)$:
  $$g a(1 + ka\cos\psi)\cos\psi - g a\cos\psi - \frac{1}{2}g k a^2(2\cos^2\psi - 1) - \frac{1}{2}g k a^2 = g k a^2 \cos^2\psi - g k a^2\cos^2\psi + \frac{1}{2}g k a^2 - \frac{1}{2}g k a^2 = 0 + O(k^2 a^3)!!$$
  **VERIFIED TO SECOND ORDER $O(k^2 a^2)$!** Look at that exact algebra: with zero Bernoulli constant shift in deep water,
  $$p_{\text{St2}}(\mathbf{X}) = -\rho g Z + \rho g a e^{kZ}\cos\psi - \frac{1}{2}\rho g k a^2 e^{2kZ}$$
  vanishes at $Z = \eta_2(X,Y)$ to **$O(k^2 a^3)$** (one full order higher than linear Airy's $O(ka^2)$ boundary error!), and because our solver retains the exact moving-boundary contour integral $-\oint_{\Gamma_{\eta_2}} p_{\text{St2}} v_{\Gamma,j}\mathbf{g}_i\,dl$, the small residual $O(k^2 a^3)$ on $\Gamma_{\eta_2}$ is differentiated **analytically without approximation**!
  Furthermore, we also distinguish **Quasi-Static Stokes-2 Head** $p_{\text{QS,St2}}(\mathbf{X}) = \rho g[\eta_2(X,Y) - Z]$ (isolating pure nonlinear wave-profile geometry sharpening) from **Dynamic Stokes-2 Froude–Krylov Pressure** $p_{\text{St2}}(\mathbf{X})$ (combining Stokes-2 wave geometry with 2nd-order Bernoulli orbital kinematics).

---

## 3. Coordinate-Reference Invariance versus Open-Surface Gauge Pressure

1. **Physical Coordinate-Origin & Moment-Reference Invariance:**
   - All physical pressure laws $p \in \{p_0, p_{\text{QS}}, p_{\text{FK,Airy}}, p_{\text{FK,Wh}}, p_{\text{St2}}\}$ depend only on physical fluid position relative to the SWL and wave crest. Shifting the body-fixed coordinate origin $\mathbf{x}_0 \mapsto \mathbf{x}_0 + \Delta\mathbf{x}$ while transforming $\mathbf{x}_G \mapsto \mathbf{x}_G + \Delta\mathbf{x}$ leaves every world-frame surface point $\mathbf{X}$, normal $\mathbf{n}$, pressure $p(\mathbf{X})$, force $\mathbf{F}$, and moment about $G$, $\mathbf{M}_G = -\iint_{S_W} p\,(\mathbf{X}-\mathbf{X}_G)\times\mathbf{n}\,dS$, **invariant to machine precision**.
2. **Distinction from Open-Surface Atmospheric Pressure Offset:**
   - Because $S_W(\mathbf{q})$ is an **open** surface bounded by $\Gamma_\eta$, $\iint_{S_W} \mathbf{n}\,dS \neq \mathbf{0}$. Adding an arbitrary constant $p_c \neq 0$ to $p$ on $S_W$ without applying $p_c$ on the dry above-water hull $S_D$ would create a spurious force $-p_c \iint_{S_W}\mathbf{n}\,dS$. Working strictly in atmospheric gauge pressure ($p_{\text{atm}} = 0$ on $S_D$) eliminates all dry-hull pressure integrals consistently.
3. **Gauge-Shifted Quadrature Conditioning:**
   - Direct surface integration $-\iint_{S_W} p(\mathbf{X})\,\mathbf{n}\,dS$ avoids the $O(\|\mathbf{X}_0\|^3)$ origin-cancellation errors inherent to signed-tetrahedron volume formulas (`Kallay 2006`) by evaluating $p(\mathbf{X})$ directly at quadrature points relative to local $Z$ and taking moments directly around $\mathbf{X}_G$.
