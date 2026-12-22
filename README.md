# 1D finite-volume Poisson solver for a charged dielectric interface.

## Overview
This repository contains a 1D solver for the Poisson equation across an interface between two dielectric media (e.g. air-water or air-kerosene) carrying a surface charge. This work is motivated by the case study of streamer discharges at the air-water interface on the surface of a droplet in Ouali et al. (2024). In the article Poisson is used to compute the variable electric field starting from values of density of charge and surface charge at the interface obtained by the drift-diffusion transport equations, while in this repository these values are prescribed. The solver uses a conservative finite-volume method which is verified in three steps against analytical solutions: single material, two materials and two materials with surface charge at the interface.

### Key Results

- **Step 1 (single material):** with a uniform volume charge the scheme is second-order accurate, $e_{max} \propto h^2$ (the error decreases by a factor of 4 each time $N$ is doubled); for $\rho_0 = 0$ it is exact.
- **Step 2 (two materials):** the harmonic mean of the permittivities at the interface face reproduces the exact solution to machine precision ($e_{max} \sim 10^{-16}$), whereas an arithmetic mean would give a 9% error.
- **Step 3 (surface charge):** the jump condition $D_l - D_g = \sigma$ is also imposed exactly ($e_{max} \sim 10^{-16}$, for both water and kerosene). The surface charge barely affects the strong field in the gas (~1%), but strongly modifies the weak field in the liquid, which doubles or even reverses its sign.


## Physical model

The domain is a 1D gap of length $L$ between two electrodes. The interface at $x = d_1$ separates air ($0 < x < d_1$) from a liquid ($d_1 < x < L$), each with its own permittivity (in the single-material case, the two permittivities are equal).

| Symbol | Value | Description |
|---|---|---|
| $L$ | 2 mm | Gap length |
| $d_1$ | 1 mm | Interface position |
| $V_{left}$ | 10 kV | Potential of the left electrode |
| $V_{right}$ | 0 V | Potential of the right electrode |
| $\varepsilon_{r,1}$ | 1 | Relative permittivity of air |
| $\varepsilon_{r,2}$ | 80 | Relative permittivity of water |
| $\varepsilon_0$ | 8.854 × 10⁻¹² F/m | Vacuum permittivity |
| $\rho_0$ | 0.05 C/m³ | Uniform volume charge density (step 1) |
| $\sigma$ | 0, ±10⁻⁴ C/m² | Surface charge density at the interface (step 3) |

Combining Gauss's law

$$\frac{dD}{dx} = \rho$$

with the constitutive equation $D = \varepsilon E$ and the definition of the potential $E = -\dfrac{d\varphi}{dx}$ gives the *Poisson equation*

$$-\frac{d}{dx}\left(\varepsilon \frac{d\varphi}{dx}\right) = \rho$$

that governs the electrostatic potential $\varphi$ in the gap, where:
- $D$ is the electric displacement;
- $E$ is the electric field;
- $\rho$ is the volume charge density;
- $\varepsilon(x) = \varepsilon_0\,\varepsilon_r(x)$ is the permittivity, piecewise constant and discontinuous at the interface.

The equation is written in *conservative form*, i.e. as the derivative of a flux. This is required because $\varepsilon$ is discontinuous at the interface, and so is $d\varphi/dx$: the expanded form $-\varepsilon\,\varphi'' - \varepsilon'\varphi' = \rho$ would involve $\varepsilon'$ and $\varphi''$, which do not exist at $x = d_1$. Their product $D = -\varepsilon\,d\varphi/dx$, instead, is continuous across the interface (for $\sigma = 0$), and the conservative form only differentiates this quantity.

Dirichlet conditions are applied at the extremes of the domain:

$$\varphi(0) = V_{left}, \qquad \varphi(L) = V_{right}$$

while at the interface:

$$D_l - D_g = \sigma, \qquad \varphi(d_1^-) = \varphi(d_1^+)$$

where $\sigma$ is the surface charge density and the subscripts $g$ and $l$ denote the gas and liquid sides. These conditions are derived by integrating over a thin layer $[d_1 - \delta,\, d_1 + \delta]$ and letting $\delta \to 0$. Gauss's law, with the surface charge written as $\sigma\,\delta(x - d_1)$, gives the jump of $D$: the volume charge contribution vanishes, while the surface charge does not. The relation $E = -d\varphi/dx$ gives the continuity of $\varphi$, since $E$ remains finite. 

*Note:* $\rho$ is prescribed as uniform along the gap and $\sigma$ as a fixed value. The model can describe the direction normal to a planar interface between two materials in a two-electrode gap.

## Numerical method

The domain is divided into $N$ uniform cells of length $h = L/N$, with centres at $x_i = (i - \tfrac{1}{2})\,h$. The method is cell-centred: the unknowns $\varphi_i$ are located at the cell centres $x_i$. The mesh is built so that the interface lies on a cell face,  $d_1 = n_{gas}\,h$. In this way each cell contains a single material, and the two half-cells adjacent to the interface have the same length $h/2$, which leads to a simple harmonic mean for the face permittivity (see below). The code checks this condition and stops otherwise.
Mesh's scheme below:

```
V_left |  1  |  2  | ... | n_gas | n_gas+1 | ... |  N  | V_right
                                 ↑
                      interface (face n_gas + 1/2)
```


Integrating the Poisson equation over cell $i$ gives its balance:

$$D_{i+1/2} - D_{i-1/2} = \rho\, h$$

where $i \pm 1/2$ denote the right and left faces of the cell, and $\rho h$ is the charge contained in the cell. Since the scheme is conservative, each face has a single value of the flux $D$, shared by the two adjacent cells, so Gauss's law holds exactly at the discrete level.

On an internal face, the flux is approximated by a finite difference:

$$D_{i+1/2} = -\varepsilon_{i+1/2}\,\frac{\varphi_{i+1} - \varphi_i}{h}$$

The same expression is used for every internal face; only the face permittivity $\varepsilon_{i+1/2}$ needs to be defined. On a face between two cells of the same material it is simply the permittivity of that material, but on the interface $\varepsilon$ jumps and its value is not defined. To determine it, the potential $\varphi_I$ is introduced.
At the interface $n + 1/2$ (with $n = n_{gas}$), the flux is written separately on the two half-cells of length $h/2$, each with its own permittivity:

$$D_g = -\varepsilon_g\,\frac{\varphi_I - \varphi_n}{h/2}, \qquad D_l = -\varepsilon_l\,\frac{\varphi_{n+1} - \varphi_I}{h/2}$$

Imposing the continuity of $D$ at the interface ($\sigma = 0$), $D_g = D_l$, gives the interface potential as a permittivity-weighted average:

$$\varphi_I = \frac{\varepsilon_g\,\varphi_n + \varepsilon_l\,\varphi_{n+1}}{\varepsilon_g + \varepsilon_l}$$

This formula shows that the potential of the material with the higher permittivity (here, the liquid) has a stronger influence on the interface potential.

Substituting $\varphi_I$ into $D_g$ (or $D_l$) eliminates the interface potential, and the flux takes the same form as on any other internal face:

$$D_{n+1/2} = -\varepsilon_h\,\frac{\varphi_{n+1} - \varphi_n}{h}, \qquad \varepsilon_h = \frac{2\,\varepsilon_g\,\varepsilon_l}{\varepsilon_g + \varepsilon_l}$$

where $\varepsilon_h$ is the harmonic mean of the two permittivities. When the two cells have the same permittivity, $\varepsilon_h$ reduces to it, so the harmonic mean is used on every internal face. The arithmetic mean, $(\varepsilon_g + \varepsilon_l)/2$, which may seem the most natural choice without this derivation, gives $40.5\,\varepsilon_0$ instead of $1.98\,\varepsilon_0$ for air and water, and a 9% error in the solution.

In the presence of a surface charge $\sigma$ at the interface, the procedure is the same. The interface potential is first obtained from the jump condition $D_l - D_g = \sigma$:

$$\varphi_I = \frac{\varepsilon_g\,\varphi_n + \varepsilon_l\,\varphi_{n+1} + \sigma h/2}{\varepsilon_g + \varepsilon_l}$$

and then substituted into the two half-cell fluxes:

$$D_g = -\varepsilon_h\,\frac{\varphi_{n+1} - \varphi_n}{h} - \frac{\varepsilon_g}{\varepsilon_g + \varepsilon_l}\,\sigma, \qquad D_l = -\varepsilon_h\,\frac{\varphi_{n+1} - \varphi_n}{h} + \frac{\varepsilon_l}{\varepsilon_g + \varepsilon_l}\,\sigma$$

### Boundary cells

On the electrode faces the potential is known directly on the face, so the flux is computed over a half-cell of length $h/2$ between the cell centre and the electrode:

$$D_{1/2} = -\varepsilon_1\,\frac{\varphi_1 - V_{left}}{h/2}, \qquad D_{N+1/2} = -\varepsilon_N\,\frac{V_{right} - \varphi_N}{h/2}$$

where $1/2$ and $N + 1/2$ denote the left and right electrode faces. The other face of each boundary cell is internal and is treated as above. This one-sided approximation is exact for a linear potential, but not for a parabolic one: it is the only source of discretization error in step 1, which remains second order globally (see Verification).

### Linear system and Thomas algorithm

Substituting the face fluxes into the balance of cell $i$ gives one linear equation (thanks to the approximation of the potential derivatives) per cell:

$$-\frac{\varepsilon_{i-1/2}}{h}\,\varphi_{i-1} + \frac{\varepsilon_{i-1/2} + \varepsilon_{i+1/2}}{h}\,\varphi_i - \frac{\varepsilon_{i+1/2}}{h}\,\varphi_{i+1} = \rho\,h$$

In the boundary cells, the electrode face contributes $2\varepsilon/h$ to the diagonal and $2\varepsilon V/h$ to the right-hand side; the surface charge only modifies the right-hand side of the two interface cells. The whole system can therefore be written as $A\,\varphi = d$, where $A$ is an $N \times N$ tridiagonal matrix, $\varphi$ is the vector of the unknowns at the cell centres, and $d$ is the vector of the known terms.

The system is solved with the Thomas algorithm, i.e. Gaussian elimination specialised to tridiagonal matrices (forward elimination followed by back substitution), which requires $O(N)$ operations. The algorithm is implemented in a Fortran module (`thomas_module.f90`) shared by all three steps. 


## Verification

The solver is verified against an exact analytical solution of the Poisson equation at each step. The error is measured as the maximum difference between the numerical and exact potentials, normalised by the applied voltage:

$$e_{max} = \frac{\max_i \left|\varphi_i - \varphi_{ex}(x_i)\right|}{V_{left} - V_{right}}$$

### Step 1 — Single material

The gap is filled with air ($\varepsilon = \varepsilon_0$) and $\rho_0$ is uniform along $x$.

For $\rho_0 = 0$ the exact solution is linear. Since the slope is the same everywhere, the finite differences are exact on every face, including the electrode faces, and the error is at machine precision.

For $\rho_0 = 0.05$ C/m³ the exact solution is a parabola:

$$\varphi_{ex}(x) = V_{left} + (V_{right} - V_{left})\,\frac{x}{L} + \frac{\rho_0}{2\varepsilon}\,x\,(L - x)$$

For a parabola, the slope of a secant equals the derivative at the midpoint of the interval. On internal faces this midpoint is the face itself, so the flux is exact; on the electrode faces the half-cell difference is evaluated at one end of the interval, which is the only source of error. With a uniform $\rho_0$ the parabola has the same curvature everywhere, so the same error arises at both ends, and the whole numerical profile is shifted by the same amount. The resulting error is uniform along the gap and decreases by a factor of 4 each time $N$ is doubled, so the scheme is second-order accurate.
The convergence study is performed by doubling $N$ from 10 to 320 (script `run_convergence.sh`):

| $N$ | $e_{max}$ | ratio |
|---|---|---|
| 10  | 2.8235 × 10⁻³ | — |
| 20  | 7.0589 × 10⁻⁴ | 4.00 |
| 40  | 1.7647 × 10⁻⁴ | 4.00 |
| 80  | 4.4118 × 10⁻⁵ | 4.00 |
| 160 | 1.1029 × 10⁻⁵ | 4.00 |
| 320 | 2.7573 × 10⁻⁶ | 4.00 |

![Step 1 profile](profile.png)
*Numerical and exact potential for N = 10 (left) and error along the gap (right).*

![Step 1 convergence](convergence.png)
*Maximum error versus cell size: the slope 2 confirms second-order accuracy.*

### Step 2 — Two materials

Two materials with different permittivities (air and water) fill the gap with $\rho_0 = 0$ and $\sigma = 0$.

In each material the Poisson equation with $\rho = 0$ reduces to $d^2\varphi/dx^2 = 0$, so the exact solution is linear (as seen in step 1):

$$\varphi_g(x) = A\,x + B \quad (0 < x < d_1), \qquad \varphi_l(x) = C\,x + E \quad (d_1 < x < L)$$

The four constants are determined by the two boundary conditions at the electrodes and the two interface conditions:

$$
\begin{cases}
\varphi_g(0) = V_{left} \\
\varphi_l(L) = V_{right} \\
\varphi_g(d_1) = \varphi_l(d_1) \\
\varepsilon_g\,\dfrac{d\varphi_g}{dx}\Big|_{d_1} = \varepsilon_l\,\dfrac{d\varphi_l}{dx}\Big|_{d_1}
\end{cases}
$$

The first two conditions give $B = V_{left}$ and $E = V_{right} - C L$, so that $\varphi_l(x) = V_{right} + C\,(x - L)$. The continuity of $D$ gives $\varepsilon_g A = \varepsilon_l C$, i.e. $C = (\varepsilon_g/\varepsilon_l)\,A$. Substituting into the continuity of $\varphi$, with $d_2 = L - d_1$:

$$V_{left} + A\,d_1 = V_{right} - \frac{\varepsilon_g}{\varepsilon_l}\,A\,d_2$$

and therefore

$$A = -\frac{V_{left} - V_{right}}{d_1 + \dfrac{\varepsilon_g}{\varepsilon_l}\,d_2}, \qquad C = -\frac{V_{left} - V_{right}}{\dfrac{\varepsilon_l}{\varepsilon_g}\,d_1 + d_2}$$

With $\rho = 0$ the exact solution is piecewise linear, and the electrode faces are exact (Step 1): the only possible source of error is the treatment of the interface. This step therefore checks whether the harmonic-mean treatment of the interface reproduces the exact solution.

From the exact solution, the interface potential is

$$\varphi_I = \varphi_g(d_1) = V_{left} + A\,d_1 = \frac{V_{left}}{1 + \varepsilon_l/\varepsilon_g} = \frac{V_{left}}{81} \approx 123.5\ \text{V}$$

for $d_1 = d_2$, $V_{right} = 0$ and $\varepsilon_l = 80\,\varepsilon_g$: almost the whole voltage drops across the gas. The interface lies on a cell face, so no cell centre falls exactly on it, but the cells on either side ($x = 0.9$ and $1.1$ mm, $\varphi = 1111.1$ and $111.1$ V) lie exactly on the two exact lines.

The electric field is piecewise constant: $E_g = -A \approx 9.88$ kV/mm in the gas and $E_l = -C \approx 0.123$ kV/mm in the liquid, a ratio of $\varepsilon_l/\varepsilon_g = 80$. On the interface face the field is discontinuous and has no single value: the intermediate point ($\approx 5$ kV/mm) is the face value $D/\varepsilon_h$ computed by the scheme, while $D$ itself is continuous.

Since the exact solution is piecewise linear and the harmonic mean imposes the continuity of $D$ exactly, the scheme reproduces it to machine precision: $e_{max} = 1.8 \times 10^{-16}$ for $N = 10$. As a consistency check, setting $\varepsilon_{r,2} = 1$ recovers the single-material solution of Step 1.

![Step 2 profile](profile2.png)
*Potential (left) and electric field (right) for air and water, N = 10; markers: FV, dashed lines: exact solution.*

### Step 3 — Surface charge

The same two materials as in Step 2, with $\rho_0 = 0$ and three surface charge densities: $\sigma = 0$ and $\sigma = \pm 10^{-4}$ C/m². The procedure is the same as in Step 2, with the jump condition at the interface instead of the continuity of $D$:

$$
\begin{cases}
\varphi_g(0) = V_{left} \\
\varphi_l(L) = V_{right} \\
\varphi_g(d_1) = \varphi_l(d_1) \\
\varepsilon_g\,\dfrac{d\varphi_g}{dx}\Big|_{d_1} - \varepsilon_l\,\dfrac{d\varphi_l}{dx}\Big|_{d_1} = \sigma
\end{cases}
$$

which gives

$$A = -\frac{(V_{left} - V_{right}) - \sigma\,d_2/\varepsilon_l}{d_1 + \dfrac{\varepsilon_g}{\varepsilon_l}\,d_2}, \qquad C = -\frac{(V_{left} - V_{right}) + \sigma\,d_1/\varepsilon_g}{\dfrac{\varepsilon_l}{\varepsilon_g}\,d_1 + d_2}$$

For $\sigma = 0$ these reduce to the Step 2 solution.

The exact solution is still piecewise linear and the jump in permittivity has already been verified in Step 2, so the only possible source of error in this case is the treatment of the jump condition on the flux. This is the condition that governs charge accumulation on dielectric surfaces in discharge models (Ouali et al., 2024).

For $\sigma = 0$ the Step 2 solution is recovered exactly ($e_{max} = 1.8 \times 10^{-16}$). For $\sigma = +10^{-4}$ and $-10^{-4}$ C/m² the error remains at machine precision ($e_{max} = 3.4 \times 10^{-16}$ and $1.8 \times 10^{-16}$ for $N = 10$), so the jump condition is imposed exactly.

The surface charge shifts the interface potential by $\pm 139.4$ V, from $123.5$ V to $262.9$ V and $-16.0$ V respectively. Since the problem is linear, the two cases are exactly symmetric with respect to $\sigma = 0$. The effect on the electric field is very different in the two materials: in the gas, where the field is large, it changes by only about $1.4\%$ ($9.88 \to 9.74$ and $10.02$ kV/mm), while in the liquid, where the field is weak, it more than doubles for $\sigma > 0$ ($0.123 \to 0.263$ kV/mm) and even reverses its sign for $\sigma < 0$ ($-0.016$ kV/mm).

The same three cases with $\varepsilon_{r,2} = 2$, representative of a liquid fuel such as kerosene, also give errors at machine precision ($e_{max} \leq 3.6 \times 10^{-16}$), so that the treatment of the jump condition at the interface is exact regardless of the contrast in permittivity.

![Step 3 surface charge](profile3.png)
*Left: effect of the surface charge on the potential, $\varphi(\sigma) - \varphi(\sigma = 0)$. Right: electric field in the liquid for the three values of $\sigma$. N = 10; markers: FV, dashed lines: exact solution.*

## Repository structure

| File | Description |
|---|---|
| `poisson1.f90` | Step 1: single material, uniform volume charge |
| `poisson2.f90` | Step 2: two materials, harmonic-mean face permittivity |
| `poisson3.f90` | Step 3: two materials with surface charge at the interface |
| `thomas_module.f90` | Thomas algorithm for tridiagonal systems |
| `run_convergence.sh` | Convergence study of Step 1 (N = 10 … 320) |
| `run_profile3.sh` | Runs Step 3 for σ = 0, ±10⁻⁴ C/m² |
| `plot_profile.py`, `plot_convergence.py` | Figures of Step 1 |
| `plot_profile2.py` | Figure of Step 2 |
| `plot_profile3.py` | Figure of Step 3 |

## How to run

Requirements: `gfortran`, Python 3 with `numpy` and `matplotlib`.

```bash
# Step 1: single run and convergence study
gfortran thomas_module.f90 poisson1.f90 -o poisson1
echo 10 | ./poisson1
python3 plot_profile.py
./run_convergence.sh

# Step 2
gfortran thomas_module.f90 poisson2.f90 -o poisson2
echo 10 | ./poisson2
python3 plot_profile2.py

# Step 3 (reads N and σ)
./run_profile3.sh
python3 plot_profile3.py
```

## Limitations and next steps

- 1D model.
- Interface on a cell face: an arbitrary one would require a distance-weighted harmonic mean.
- $\rho$ and $\sigma$ are prescribed: a time-dependent $\sigma$, as in discharge models, would require charge transport equations.
- Steps 2 and 3 are verified with $\rho = 0$ only; a convergence study with $\rho \neq 0$ in both materials is a natural extension.
- Next step: a 2D droplet geometry, which requires an iterative solver and a treatment of curved interfaces.

## Use of AI

I used an AI assistant (Claude) as a tutor throughout this project. It explained the physics and the numerical methods, and supported me while I wrote the Fortran and Python code, by explaining the syntax, reviewing and debugging my code, and occasionally providing short snippets. It also helped me draft and edit the text of this report from my notes. All results were produced and checked by me.

## References

- A. Ouali, L. Sebih, A. Herrmann, F. Valensi, A. Hamdan, *Propagation of nanosecond discharge in an air gap containing a water droplet: modelling and comparison with time-resolved images*, J. Phys. D: Appl. Phys. **57**, 315202 (2024).
