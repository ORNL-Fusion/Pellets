# Analytic PELLET example case

This simple example demonstrates how to run PELLET using only the input `nml_pellet.dat` namelist file, there's no need for an external GEQDSK (or other) equilibrium file, no experimental plasma profiles, and no machine specific parameters.

## How to run

From the analytic example root directory (the current directory), assuming the build instructions outlined in the main Pellets repository were followed, run

`../../build/xpellet`

## Some general information about the setup

### Relevant flag settings

- `k_equil = 0`: equilibrium is generated analytically.
- `k_readd = 0`: plasma profiles are generated analytically.
- `k_pel = 6`: "Parks-Q" ablation model [Parks, P. B. and Turnbull, R. J. (1978)](https://doi.org/10.1063/1.862088).
- `k_ped = 1`: the plasma profiles include an analytic pedestal model. 
- `k_drift = 0`: no $\nabla B$ drift is applied.


### Magnetic equilibrium

The equilibrium is created using the major and minor radii (`r0`,`a0`), the axis shift (`s0`), the axis and edge elongation (`e0`,`e1`), and the edge triangularity (`d1`). The magnetic equilibrium constructed using the values in the analytic example `nml_pellet.dat` is shown in [Fig. 1](#fig-1). 

<a id="fig-1"></a>
![Magnetic Equilibrium](./figs/analytic_example_equilibrium.png) \
*Fig. 1: The magnetic equilibrium for the analytic example.*

### Plasma profiles

Profiles for $T_e$ and $n_e$ are generated using `te0, te1, px_te, qx_te,` and `rl_te`, with the pedestal region created with `pedte` and `pedwid` (similarly for the density, `den0, den1,...` etc). The plasma profiles constructed using the values in the analytic example `nml_pellet.dat` are shown in [Fig. 2](#fig-2).

<a id="fig-2"></a>
![Plasma Profiles](./figs/analytic_example_profiles.png) \
*Fig. 2: The plasma profiles for the analytic example.*

### Pellet trajectory

The launch and target points for the injected pellet's trajectory are set by `rseg_p`. We use the default cylindrical coordinates [R, $\phi$, Z] (flag `k_seg_p = 0`) to define an LFS launch from the outboard midplane. The target is set near the magnetic axis at $R = 1.70$ m. The pellet trajectory defined in the analytic example `nml_pellet.dat` is shown in [Fig. 3](#fig-3).

> [!Note]
> In this example we know that the pellet fully ablates before reaching the prescribed target point. In many cases this may not be known and the target point can be set such that the trajectory covers the entire plasma (and a little beyond $\rho=1$): then, a (harmless) outside-domain warning will be generated when the pellet trajectory is tracked.

<a id="fig-3"></a>
![Pellet Trajectory](./figs/analytic_example_trajectory.png) \
*Fig. 3: The pellet's trajectory once it's injected into the plasma.*

