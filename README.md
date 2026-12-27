# BOND-MODEL: Bond, capillary and trapping number effects for gas condensate reservoirs

An add-on for the compositional simulator of [MRST](https://www.sintef.no/projectweb/mrst/). When interfacial tension (IFT)
between gas and condensate is low, gravity (Bond number) and viscous force (capillary number) can
overcome the capillary force that traps the condensate. The relative permeability then moves from the
base curve towards straight miscible lines.

![Condensate saturation in four scenarios](figures/exampleForceRegimes.gif)

*Condensate saturation around the well on the same reservoir. Only the pressures differ.*

## Start
You need MATLAB and [MRST 2026a](https://github.com/SINTEF-AppliedCompSci/MRST/releases/tag/2026a). No toolboxes.

```matlab
cd BOND-MODEL
startup_condensate('path/to/MRST')
exampleGasCondensate               % start here
run_tests                          % about 1 minute
```

## Use it in your own model
```matlab
model = GasCondensateModel(G, rock, fluid, mixture, 'rule', 'larger', 'tau', 4);
```
Use it in place of `GenericOverallCompositionModel`. Wells, boundary conditions and schedules do not change.

| Option | Meaning | Default |
|---|---|---|
| `rule` | `none`, `bond`, `capillary`, `larger`, `sum`, `pope` | `larger` |
| `tau` | Delay in phase separation, T_N = N/tau | 1 |
| `NbRef` | Reference Bond number (SPE-224724) | 3e-6 |
| `NcRef` | Reference capillary number. **Provisional**, not measured for this rock | 6e-5 |
| `np` | Blending exponent | 1 |
| `ift` | `parachor`, or a struct with `p` [Pa] and `sigma` [N/m] | `parachor` |
| `parachor` | One value per component | from molar mass |
| `relperm` | Options for `condensateRelPerm`, e.g. `{'sor', 0.15, 'krbG', @(s) s.^3}` | Fig. 4b curves |
| `coupling` | `implicit`, `iterate` or `lagged` | `implicit` |

Results for every cell are in `states{k}.condensate`: `IFT`, `BondNumber`, `CapillaryNumber`,
`TrappingNumber` and `DrivingRatio`. `condensateReport` gives production, productivity index and condensate volume.

## Examples
All use the reservoir and fluid of SPE-224724. Each one prints its results, makes a plot and saves a GIF.
IFT comes from the table of the original `main.m`, except in `exampleGasCondensate`, which uses parachors.

| Example | What it shows | Pressure, edge to well |
|---|---|---|
| `exampleGasCondensate` | Start here: every step explained | 29 to 22 MPa |
| `exampleBondOnly` | Only the Bond number | 29 to 22 MPa |
| `exampleCapillaryOnly` | Only the capillary number | 29 to 22 MPa |
| `exampleHighViscous` | Fast flow: viscous near the well, Bond further out | 29 to 22 MPa |
| `exampleLowViscous` | Very slow flow: only Bond is active | 27.1 to 27 MPa |
| `exampleHighBondEffect` | Slow flow and low IFT: Bond controls most of the bank | 27.3 to 26.8 MPa |
| `exampleCapillaryForce` | Slow flow and high IFT: capillary force holds the condensate | 22 to 21.5 MPa |
| `exampleTrappingNumber` | Larger ratio, sum and Pope trapping number | 29 to 22 MPa |
| `exampleTau` | tau = 0.25, 1 and 4 | 27.3 to 26.8 MPa |
| `exampleForceRegimes` | The four pressure cases side by side | all |

### Results
Change in productivity index at the end of the run, compared with no effect (tau = 4):

| Case | Bond only | Capillary only | Larger ratio (both) |
|---|---|---|---|
| High viscous force, 50 days | +4.5% | +35.2% | +44.4% |
| High Bond effect, 495 days | +28.1% | +14.2% | +31.9% |
| Low viscous force, 495 days | +18.1% | 0% | +18.1% |
| Capillary force dominates, 495 days | 0% | 0% | 0% |

Combination rules, high viscous case: larger ratio +44.4%, Pope trapping number +46.6%, sum +56.9%.
Effect of tau, high Bond case, Bond only: +8.0% (tau = 0.25), +18.2% (tau = 1), +28.1% (tau = 4).

Drawdown decides between viscous force and Bond, because N_C/N_B = k_rg grad(p)/(drho g) and IFT cancels.
IFT decides whether either of them can beat the capillary force.

### Condensate saturation over time

<details><summary><b>Start here</b> (<code>exampleGasCondensate</code>)</summary>

![Start here](figures/exampleGasCondensate.gif)

![Start here, results](figures/exampleGasCondensate.png)

</details>

<details><summary><b>Only the Bond number</b> (<code>exampleBondOnly</code>)</summary>

![Only the Bond number](figures/exampleBondOnly.gif)

![Only the Bond number, results](figures/exampleBondOnly.png)

</details>

<details><summary><b>Only the capillary number</b> (<code>exampleCapillaryOnly</code>)</summary>

![Only the capillary number](figures/exampleCapillaryOnly.gif)

![Only the capillary number, results](figures/exampleCapillaryOnly.png)

</details>

<details><summary><b>High viscous force</b> (<code>exampleHighViscous</code>)</summary>

![High viscous force](figures/exampleHighViscous.gif)

![High viscous force, results](figures/exampleHighViscous.png)

</details>

<details><summary><b>Low viscous force</b> (<code>exampleLowViscous</code>)</summary>

![Low viscous force](figures/exampleLowViscous.gif)

![Low viscous force, results](figures/exampleLowViscous.png)

</details>

<details><summary><b>High Bond effect</b> (<code>exampleHighBondEffect</code>)</summary>

![High Bond effect](figures/exampleHighBondEffect.gif)

![High Bond effect, results](figures/exampleHighBondEffect.png)

</details>

<details><summary><b>Capillary force dominates</b> (<code>exampleCapillaryForce</code>)</summary>

![Capillary force dominates](figures/exampleCapillaryForce.gif)

![Capillary force dominates, results](figures/exampleCapillaryForce.png)

</details>

<details><summary><b>Larger ratio, sum and Pope trapping number</b> (<code>exampleTrappingNumber</code>)</summary>

![Larger ratio, sum and Pope trapping number](figures/exampleTrappingNumber.gif)

![Larger ratio, sum and Pope trapping number, results](figures/exampleTrappingNumber.png)

</details>

<details><summary><b>Effect of tau</b> (<code>exampleTau</code>)</summary>

![Effect of tau](figures/exampleTau.gif)

![Effect of tau, results](figures/exampleTau.png)

</details>


## Is the base case correct?
`validation/validateBaseCase.m` compares the case without any effect with steady-state theory, which uses no grid.
The condensate saturation agrees within 0.0001 at the same pressure.

![Base case against steady-state theory](figures/validateBaseCase.png)

The sharp drop to zero is physical. Condensate must exceed its residual saturation (0.2) before it can flow, and
there is none where the pressure is above the dew point.

### Effect of the grid
The default grid has 59 x 59 cells, each 1.2 times wider than the last. The original 43 x 43 grid of SPE-224724 is
available with `'grid', 'paper'` in `setupSPE224724`. It is coarse from 5.5 m to 50 m from the well, so it puts the edge of
the condensate bank at about 20 m instead of about 13 m, and shows a small false bump in saturation at 5 m when the flow is slow.

Change in productivity index, default grid / grid of SPE-224724:

| Case | Bond only | Capillary only | Larger ratio (both) |
|---|---|---|---|
| High viscous force | +4.5% / +4.7% | +35.2% / +32.1% | +44.4% / +36.9% |
| High Bond effect | +28.1% / +25.2% | +14.2% / +12.9% | +31.9% / +28.4% |
| Low viscous force | +18.1% / +16.6% | 0% / 0% | +18.1% / +16.6% |
| Capillary force dominates | 0% / 0% | 0% / 0% | 0% / 0% |

On a finer grid (87 x 87 cells) the productivity index without any effect changes by 0.1% (high viscous case) and 0.1% (low viscous case).

## Equations
| | |
|---|---|
| Bond number | N_B = drho g K / sigma |
| Capillary number | N_C = mu_g v_g / sigma (Darcy gas velocity) |
| Trapping number (Pope et al. 2000) | N_T = abs(K grad(Phi_o)) / sigma, the same as abs(K (grad(Phi_g) + g (rho_g - rho_o) grad(D))) / sigma |
| Driving ratio | `larger`: R = max(N_B/N_Bref, N_C/N_Cref); `sum`: their sum; `pope`: N_T/N_Cref |
| Normalised number | N = min(1, 1/R) |
| Residual saturation (Eq. 6) | S_eff = S_r (1 - exp(-N/tau)) |
| Miscible curve (Eq. 5) | k_rm = (S - S_eff)/(1 - S_eff) |
| Relative permeability (Eq. 7) | k_r = N^(1/np) k_rb + (1 - N^(1/np)) k_rm |
| Base curves (Fig. 4b) | k_rbo = ((S_o - 0.2)/0.8)^2, k_rbg = S_g^2 |
| IFT | sigma^(1/4) = sum P_i (c_L x_i - c_V y_i) |

## The paper's original code
`paper/main.m` gives the published production table of SPE-224724. The module uses the equations and base
curves as printed in the paper and a finer grid, solved inside MRST, so its production numbers are different.

## Limits
- Oil (condensate) and gas only, no water. No non-Darcy flow.
- `NcRef` strongly affects the capillary results. Set it from core data when you have it.
- The gas mobility inside N_C comes from the last converged step, because it depends on N_C itself.
- Flow through boundary faces is not counted in N_C and N_T of the outermost cells.
- The simulations are for a flat reservoir. The trapping number formula is also tested for a vertical column.
- When the capillary number is active, thin fingers of low condensate saturation form near the well, about one cell wide,
  so they depend on the grid. With the capillary number alone they mostly fade by the end of the run; with the larger ratio
  some remain. The likely cause is that faster gas removes condensate, which lets the gas flow even faster.

## Cite
D. B. Dorhjie, A. A. Gimazov and A. Cheremisin, "Mechanistic Modeling of Pseudo-Single-Phase Flow in Gas
Condensate Reservoirs", SPE-224724-MS, SPE Gulf Oil and Gas Technology Conference (GOTECH), 2025.
[doi:10.2118/224724-MS](https://doi.org/10.2118/224724-MS)

Trapping number: G. A. Pope et al., "Modeling Relative Permeability Effects in Gas-Condensate Reservoirs With a
New Trapping Model", SPE Reservoir Evaluation & Engineering 3(2), 171-178, 2000.
[doi:10.2118/62497-PA](https://doi.org/10.2118/62497-PA)

## Licence
GNU General Public License v3, the same as MRST. See `LICENSE`.
