# A Comparison of Advection Schemes for Lid-Driven Cavity Flow

**MATH/CS 714 · University of Wisconsin–Madison · Fall 2026**<br>
Ankita Dawar, Atharva Gado, and Mitchell Erickson

How much grid refinement does each advection scheme need to reproduce the benchmark centerline velocities, and what does that accuracy cost? We compare four schemes for two-dimensional incompressible flow in a square cavity at **Re = 100 and 400**.

The [MATLAB solver](matlabScripts/PISOsolver_allSchemes.m) uses a staggered grid and PISO pressure–velocity coupling. Fourth-order compact operators for pressure gradients, velocity divergence, interpolation, and diffusion keep the focus on the advection discretization.

| Scheme | Advection discretization |
| --- | --- |
| UP1 | First-order upwind |
| UP2 | Second-order upwind |
| BUP4 | Fourth-order biased upwind |
| COMPACT4 | Fourth-order compact finite difference |

## Results

The square-cavity cases compare centerline velocities against the benchmark data of Marchi et al. Each case includes saved MATLAB solutions and PDF figures. The deep cavity doubles the height while keeping the lid length fixed. We use Richardson extrapolation to estimate convergence for the deep cavity at Re = 100.

| Case | Saved runs | Selected figures |
| --- | --- | --- |
| [Square · Re = 100](Re100/) | All four schemes, N = 8, 16, 32, 64 | [Maximum error](Re100/figures/LInfU.pdf) · [Error vs. cost](Re100/figures/LInfU_vs_eta.pdf) |
| [Square · Re = 400](Re400/) | All four schemes, N = 8, 16, 32, 64 | [Maximum error](Re400/figures/LInfU.pdf) · [Error vs. cost](Re400/figures/LInfU_vs_eta.pdf) |
| [Deep · Re = 100](deepCavity/Re100/) | COMPACT4, N = 8, 16, 32, 64 | [Streamlines](deepCavity/Re100/COMPACT4/figures/COMPACT_streamlines.pdf) · [Convergence](deepCavity/Re100/figures/convergenceAnalysis_withExtrap.pdf) |
| [Deep · Re = 400](deepCavity/Re400/) | COMPACT4, N = 64 | [Streamlines](deepCavity/Re400/figures/COMPACT_streamlines.pdf) |

## Run in MATLAB

Start in the repository root. This example plots the approach to steady state for all four schemes using the saved 64 × 64 solutions. It works in a temporary copy so the submitted figures stay intact.

```matlab
addpath(fullfile(pwd,'matlabScripts'))
caseDir = tempname;
copyfile('Re100',caseDir)
cd(caseDir)
steadyStateAnalysis
```

Run scripts by name with the **case folder** as the current directory. Scripts read and write relative to that folder.

| Script in [matlabScripts](matlabScripts/) | Purpose |
| --- | --- |
| `PISOsolver_allSchemes.m` | Run simulations and write each grid to its scheme folder as `N*.mat`. |
| `steadyStateAnalysis.m` | Plot changes in the two velocity components over time. |
| `velocityLinePlots_allSolvers.m` | Compare square-cavity centerline profiles with the benchmark. |
| `errorNorms_and_cost.m` | Plot grid convergence and error versus computational cost. |
| `flowVisualization_squareCavity.m` | Plot velocity, pressure, and streamlines for the square cavity. |
| `flowVisualization_rectangleCavity.m` | Plot the corresponding deep-cavity fields. |
| `convergenceAnalysisForRectangle.m` | Estimate convergence from the four deep-cavity grids at Re = 100. |

**Case settings:** The solver defaults to the square cavity at Re = 100. For Re = 400, set `Re = 400` and `T_final = 200`. In both benchmark scripts, use column 4 of `DNS_Marchi.csv` for Re = 100 and column 5 for Re = 400 in both `U_exp` and `V_exp`. Changing directories alone does not change these settings.

For the deep cavity, set `Ly = 2`, `J = 2*I`, and `upwindStrings = ["COMPACT4"]`. For the saved Re = 400 case, set `grids = 64` and select `COMPACT4/N64.mat` in the rectangle visualization script.

[Archive](archive/) contains the earlier standalone upwind solvers and an alternate Re = 100 velocity-error figure. The final workflow uses only the scripts in `matlabScripts/`.
