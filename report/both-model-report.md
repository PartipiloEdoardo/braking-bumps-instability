# Numerical Reproduction of Road Corrugation Instability (Both et al., 2001)

## 1. Objective

This report documents the implementation, verification, and numerical results obtained so far for the 1D road corrugation model introduced by:

> J. A. Both, D. C. Hong, and D. A. Kurtze, *"Corrugation of roads"*, Physica A **301** (2001) 545–559.

The primary goal of the C++ solver ([`src/both-model.cpp`](../src/both-model.cpp)) and Python analysis script ([`scripts/analysis-both-model.py`](../scripts/analysis-both-model.py)) is to numerically integrate the coupled nonlinear partial differential equations of the model and reproduce **Figures 5 and 6** of the paper, comparing the numerical instantaneous growth rate $\mathrm{Re}[\sigma(t)]$ and phase velocity $c(t)$ against the paper's approximate linear stability analysis.

---

## 2. Mathematical Model

In dimensionless variables (time scaled by $1/\omega_0$, horizontal position by $v_x/\omega_0$, and vertical height by $g/\omega_0^2$), the coupled equations of motion for the car height $Z(x,t)$ and the road surface profile $H(x,t)$ are (Eqs. 4–5 of Both et al., 2001):

$$\left(\frac{\partial}{\partial t} + \frac{\partial}{\partial x}\right)^2 Z + 2\Gamma \left(\frac{\partial}{\partial t} + \frac{\partial}{\partial x}\right)(Z - H) + Z - H = 0,$$

$$\frac{\partial H}{\partial t} = \Delta(H) \frac{\partial^2 H}{\partial x^2} - \alpha(H)(1 + H - Z),$$

where:
- $\Gamma = b / (2 M \omega_0)$ is the dimensionless suspension damping ratio,
- $\alpha(H)$ is the road softness / compactivity function,
- $\Delta(H)$ is the effective surface diffusion coefficient.

To model soil hardening as the road compacts ($H$ decreases over time), the paper adopts the exponential ansatz (Eq. 19 and Section 4):

$$\alpha(H) = \alpha_0 \exp(\eta_\alpha H), \qquad \Delta(H) = \Delta_0 \exp(\eta_\Delta H),$$

where $\eta_\alpha$ and $\eta_\Delta$ correspond to the hardening parameter $\varepsilon$ in the paper ($\eta_\Delta = 0$ for constant diffusion in Fig. 5; $\eta_\Delta = \eta_\alpha = \varepsilon$ in Fig. 6).

### First-Order Form in Time

Defining the vertical car velocity field $V(x,t) = \partial Z / \partial t$, the second-order PDE for $Z$ is rewritten as a first-order system in time:

$$\frac{\partial H}{\partial t} = \Delta(H) \frac{\partial^2 H}{\partial x^2} - \alpha(H)(1 + H - Z),$$

$$\frac{\partial Z}{\partial t} = V,$$

$$\frac{\partial V}{\partial t} = -2 \frac{\partial V}{\partial x} - \frac{\partial^2 Z}{\partial x^2} - 2\Gamma \left(V + \frac{\partial Z}{\partial x} - \frac{\partial H}{\partial t} - \frac{\partial H}{\partial x}\right) - (Z - H).$$

### Approximate Linear Stability Analysis

For small $\alpha$, $\Delta$, and $\beta = (1 + H_0 - Z_0)\alpha'(H_0) \approx \eta_\alpha \alpha$, the quiescent road level evolves as $\dot{H}_0 \approx -\alpha_0 e^{\eta_\alpha H_0}$, yielding (Eqs. 21–22):

$$\alpha(t) = \frac{\alpha_0}{1 + \eta_\alpha \alpha_0 t}, \qquad \beta(t) = \eta_\alpha \alpha(t), \qquad \Delta(t) = \Delta_0 (1 + \eta_\alpha \alpha_0 t)^{-\eta_\Delta / \eta_\alpha}.$$

To leading order (Eqs. 16 and 18), the time-dependent linear growth rate and phase velocity of a single mode with wave number $k$ are:

$$\mathrm{Re}[\sigma(t)] = -\beta(t) - \Delta(t) k^2 + \alpha(t) k^2 \frac{1 - k^2}{(1 - k^2)^2 + 4\Gamma^2 k^2},$$

$$c(t) = -\frac{\mathrm{Im}[\sigma(t)]}{k} = \frac{2 \alpha(t) \Gamma k^2}{(1 - k^2)^2 + 4\Gamma^2 k^2}.$$

---

## 3. How `src/both-model.cpp` Works

The solver is implemented in C++17 ([`src/both-model.cpp`](../src/both-model.cpp)) and compiled via [`Makefile`](../Makefile) (`clang++ -std=c++17 -O3 -Wall -Wextra src/both-model.cpp -o sim`).

### 3.1 Data Structures
- **`Parameters`**: holds the physical and numerical parameters (`Gamma`, `alpha0`, `delta0`, `etaAlpha`, `etaDelta`, `k`, `N`, `A0`).
- **`Status`**: stores the discretized state vectors `H`, `Z`, and `V` of length $N$.
- **`FourierModes`**: stores the extracted fundamental mode amplitude `A` and phase `phi`.

### 3.2 Spatial Discretization & Periodic Boundary Conditions
The simulation runs on a single-wavelength periodic domain of length $L = 2\pi / k$ discretized into $N = 64$ uniformly spaced grid points with spacing $\Delta x = L / N$:
- `first_derivative(f, dx, N)` computes the 2nd-order central difference $D_1$:
  $$(D_1 f)_i = \frac{f_{(i+1)\bmod N} - f_{(i-1+N)\bmod N}}{2\Delta x}.$$
- `second_derivative(f, dx, N)` computes the 3-point central stencil $D_2$:
  $$(D_2 f)_i = \frac{f_{(i+1)\bmod N} - 2 f_i + f_{(i-1+N)\bmod N}}{\Delta x^2}.$$

**Numerical stability note for `ddZ`**: in `time_derivative`, the spatial derivative $\partial^2 H / \partial x^2$ in the diffusion term uses `second_derivative(s.H, dx, N)`, whereas $\partial^2 Z / \partial x^2$ in the convective wave operator $-2\,\partial_x V - \partial_{xx} Z$ is computed as `first_derivative(dZ, dx, N)` (i.e., $D_1^2$). Using the 3-point $D_2$ for `ddZ` alongside central $D_1$ for `dV` introduces a discrete mismatch $D_2 \neq D_1^2$ whose eigenvalues have spurious positive real parts ($\sim +2/\Delta x$ at the Nyquist mode), causing unphysical exponential blow-up regardless of $\Delta t$. Using $D_1^2$ preserves the exact algebraic structure of $(\partial_t + \partial_x)^2 Z$ at the discrete level.

### 3.3 Time Integration (`combine_states`, `integrate_RK4`)
The system is integrated forward in time using the classical 4th-order Runge–Kutta method (`integrate_RK4`) with time step $\Delta t = 0.02$:
$$k_1 = f(s), \quad k_2 = f\left(s + \tfrac{\Delta t}{2} k_1\right), \quad k_3 = f\left(s + \tfrac{\Delta t}{2} k_2\right), \quad k_4 = f(s + \Delta t \, k_3),$$
$$s_{n+1} = s_n + \frac{\Delta t}{6}(k_1 + 2k_2 + 2k_3 + k_4).$$
The initial condition is a small-amplitude sinusoidal perturbation of wave number $k$:
$$H(x_i, 0) = A_0 \sin(k x_i), \qquad Z(x_i, 0) = H(x_i, 0), \qquad V(x_i, 0) = 0.$$

### 3.4 Fourier Diagnostics and CSV Output (`compute_Fourier`)
To compare the numerical solution directly against the single-mode linear stability analysis ($h \propto e^{ikx + \sigma t}$), we project $H(x,t)$ onto the fundamental Fourier mode of wave number $k$ rather than estimating amplitude and drift from raw grid extrema `(H_max - H_min)/2` or crest positions. Fourier projection automatically filters out the sinking uniform background $H_0(t)$ and any higher harmonics generated by nonlinearities, while providing a smooth, sub-grid-accurate phase $\phi(t)$ that avoids spatial discretization noise when computing the phase velocity $c$.

Every `interval = 500` time steps ($\Delta t_{\text{out}} = 500\,\Delta t = 10.0$), `main()` computes:
1. The spatially averaged road height $H_{\text{avg}} = \frac{1}{N} \sum_{i=0}^{N-1} H_i$.
2. The fundamental Fourier mode via `compute_Fourier(s.H, x, p.k)`:
   $$a_c = \frac{2}{N} \sum_{i=0}^{N-1} H_i \cos(k x_i), \qquad a_s = \frac{2}{N} \sum_{i=0}^{N-1} H_i \sin(k x_i),$$
   $$A = \sqrt{a_c^2 + a_s^2}, \qquad \phi = \mathrm{atan2}(a_s, a_c).$$
   Since $a_c \cos(kx) + a_s \sin(kx) = A \cos(kx - \phi)$, a traveling wave $A(t)\cos(k(x - ct))$ satisfies $\dot{\phi} = k c$.
3. Starting from the second output step (`step > 0`), using the stored previous values `A_prev` and `phi_prev`:
   - Instantaneous growth rate:
     $$\mathrm{Re}(\sigma) = \frac{\ln(A / A_{\text{prev}})}{\Delta t_{\text{out}}}.$$
   - Phase velocity with $2\pi$ phase unwrapping ($\Delta \phi \in (-\pi, \pi]$):
     $$c = \frac{\Delta \phi}{k \, \Delta t_{\text{out}}}.$$

All rows are written to `data/both-results.csv` with header `t,H_avg,A,ReSigma,c` and printed to standard output.

---

## 4. Analysis Script (`scripts/analysis-both-model.py`)

The Python script [`scripts/analysis-both-model.py`](../scripts/analysis-both-model.py) reads `data/both-results.csv`, discards the short initial transient ($t < 50$) during which the initial condition relaxes onto the linear eigenmode, and generates a two-panel figure:
- **Panel (a)**: $\mathrm{Re}(\sigma)$ vs. `time`,
- **Panel (b)**: phase velocity $c$ vs. `time`.

In both panels, the continuous solid line shows the numerical RK4 solution and the open circles show the approximate linear stability predictions from Eqs. (16), (18), (21), and (22). Figures are saved at 300 DPI inside `figures/`.

---

## 5. Parameters and Results for Figures 5 and 6

### Parameter Summary

| Parameter | Symbol in Paper | Figure 5 (`fig5-both.png`) | Figure 6 (`fig6-both.png`) | Description |
| :--- | :---: | :---: | :---: | :--- |
| `Gamma` | $\Gamma$ | `0.10` | `0.10` | Suspension damping |
| `alpha0` | $\alpha_0$ | `0.004` | `0.006` | Initial road softness / compactivity |
| `delta0` | $\Delta_0$ | `0.01` | `0.01` | Initial surface diffusion coefficient |
| `etaAlpha` | $\varepsilon$ | `0.5` | `0.5` | Hardening rate for $\alpha(H)$ |
| `etaDelta` | $\varepsilon$ | `0.0` | `0.5` | Hardening rate for $\Delta(H)$ |
| `k` | $k$ | `0.90` | `0.85` | Perturbation wave number |
| `N` | — | `64` | `64` | Spatial grid points |
| `A0` | — | `1e-4` | `1e-4` | Initial perturbation amplitude |
| `dt` | — | `0.02` | `0.02` | RK4 integration time step |
| `T_max` | — | `1500.0` | `1500.0` | Total simulation time (`75000` steps) |
| `dt_out` | — | `10.0` | `10.0` | Output sampling interval (`500` steps) |

### Figure 5: Hardening Softness with Constant Diffusion ($\eta_\alpha = 0.5$, $\eta_\Delta = 0.0$)

![Figure 5 reproduction](../figures/fig5-both.png)

Because $\alpha(H)$ decreases as the road compacts while $\Delta = \Delta_0$ stays constant, diffusion eventually dominates the dynamics. Consequently, $\mathrm{Re}(\sigma)$ remains negative and decreases from $\approx -0.002$ at $t=100$ to $\approx -0.0062$ at $t=1500$, while the phase velocity $c$ decays from $\approx 0.0074$ to $\approx 0.0022$. Both curves closely match the $\varepsilon = 0.5$ (circle) curves in Fig. 5 of the paper.

### Figure 6: Co-Hardening Softness and Diffusion ($\eta_\alpha = \eta_\Delta = 0.5$)

![Figure 6 reproduction](../figures/fig6-both.png)

When $\Delta(H)$ decreases at the same exponential rate as $\alpha(H)$, the ratio $\Delta/\alpha$ remains constant and all three parameters ($\alpha, \beta, \Delta$) decay as $t^{-1}$ at long times. As a result, $\mathrm{Re}(\sigma)$ remains **positive** (corrugations continue to grow algebraically) while slowly decaying from $\approx 0.0006$ at $t=100$ to $\approx 0.00018$ at $t=1500$, and $c$ decreases from $\approx 0.0060$ to $\approx 0.00145$. Both panels closely match the $\varepsilon = 0.5$ (circle) curves in Fig. 6 of the paper.
