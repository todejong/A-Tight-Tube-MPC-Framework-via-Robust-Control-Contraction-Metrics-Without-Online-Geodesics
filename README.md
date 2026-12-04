# Geodesic-Free RCCM Tube MPC

MATLAB code for the numerical examples in

> T. O. de Jong and M. Lazar, "A Tight Tube MPC Framework via Robust Control Contraction Metrics
> Without Online Geodesics," *IEEE Transactions on Automatic Control*, submitted, 2026.

Tube MPC based on robust control contraction metrics (RCCMs) normally needs a minimizing geodesic between
the nominal and the true state at every time step when the metric depends on the state. Computing that
geodesic is a nonconvex optimization problem. The paper removes this step. The nominal initial state is
optimized along an energy-admissible curve, and every curve the scheme needs comes from two energy
comparisons with a straight line. That leaves the MPC problem as the only optimization solved online, while
recursive feasibility, constraint satisfaction and input-to-state stability of the true system still hold.

## What is included

| Scheme | Description | Script |
|---|---|---|
| **T1** | Rigid tube MPC (Problem 1, Algorithm 2) | `rigid_tube_example.m` |
| **T2** | Homothetic tube MPC (Problem 2, Algorithm 2) | `homothetic_tube_example.m` |
| **T3** | Discrete-time counterpart of the homothetic tube MPC of Sasfi et al. (2023), with geodesic feedback | `T3_safi.m` |
| **NMPC** | Nominal NMPC, same model, cost and horizon, without tube or tightening | `nmpc_example.m` |

Offline design:
- `solve_contraction_inequality.m`: tightening-aware RCCM synthesis (Problem 3) using SOS, with
  W(θ) and Y(θ) polynomial in the angle
- `terminal_set_computation.m`, `terminal_set_computation_NMPC.m`: terminal costs, sets and control laws
  computed with the [sNMPC toolbox](https://github.com/mlazar04/sNMPC), for the tightened and the original
  constraints respectively

Analysis:
- `sweep_N_w.m`: sweeps the number of Clenshaw–Curtis quadrature nodes and records computation times and
  approximation errors
- `make_tables.m`: prints the table rows reported in the paper

## Examples

### Pendulum (Section VII-B), folder `pendulum/`
A full rotation of a torque-actuated pendulum from hanging down to upright. The prediction model
replaces sin θ with a fifth-order odd polynomial, and the resulting model mismatch is handled as a bounded
disturbance. The metric is state-dependent, so this example shows the computational benefit of the
geodesic-free implementation.

### Omnidirectional robot (Section VII-C), folder `robot/`
Obstacle avoidance with a bilinear Koopman model learned using SafEDMD and compared against
Higuchi & Sato (2026). *(Code to be added.)*

## Requirements

- MATLAB, including the Optimization Toolbox (`fmincon` computes the geodesic in T3)
- [CasADi](https://web.casadi.org/) with IPOPT
- [YALMIP](https://yalmip.github.io/) and [MOSEK](https://www.mosek.com/) (academic licenses are free)
- [MPT3](https://www.mpt3.org/) (needed by the sNMPC toolbox)
- [sNMPC toolbox](https://github.com/mlazar04/sNMPC): place it in `sNMPC_Toolbox/`
- Geodesic routines (`clencurt`, `compute_cheby`, `RiemannEnergy`, `energyGradient`) from
  [robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube) by Zhao et al.: place them in
  `geodesic_files/`

## How to run (pendulum)

Run the scripts from inside the `pendulum/` folder, in this order:

```matlab
solve_contraction_inequality      % RCCM synthesis        -> learned_rccm/rccm.mat
terminal_set_computation          % terminal ingredients for T1, T2
terminal_set_computation_NMPC     % terminal ingredients for the NMPC
rigid_tube_example                % T1
homothetic_tube_example           % T2
T3_safi                           % T3
nmpc_example                      % NMPC
sweep_N_w                         % optional: quadrature sweep
make_tables                       % prints the table rows
```

Precomputed metrics, terminal ingredients and results are included in `learned_rccm/`,
`terminal_ingredients/` and `plot_data/`. Because of these files, you can run the closed-loop scripts or
`make_tables.m` without first repeating the offline design.

### Folder structure

```
pendulum/
├── shared/                 curve, energy and feedback routines used by all schemes
├── rccm_method/            routines specific to T1, T2 (energy rules, tail of the curve)
├── hs_method/              geodesic computation for T3
├── learned_rccm/           synthesized metric and feedback
├── terminal_ingredients/   terminal costs, sets and control laws
├── plot_data/              saved closed-loop results and computation times
└── figures/                figures in the paper
```

## Citation

If you use this code, please cite:

```bibtex
@article{deJong2026geodesicfree,
  author  = {de Jong, Thomas O. and Lazar, Mircea},
  title   = {A Tight Tube {MPC} Framework via Robust Control Contraction Metrics Without Online Geodesics},
  journal = {IEEE Transactions on Automatic Control},
  year    = {2026},
  note    = {Submitted}
}
```

The terminal ingredients are computed with the sNMPC toolbox. Please also cite it:

```bibtex
@article{Eyuboglu2022sNMPC,
  author  = {Ey{\"u}bo{\u{g}}lu, Mert and Lazar, Mircea},
  title   = {{sNMPC}: A {MATLAB} Toolbox for Computing Stabilizing Terminal Costs and Sets},
  journal = {IFAC-PapersOnLine},
  volume  = {55},
  number  = {30},
  pages   = {19--24},
  year    = {2022},
  doi     = {10.1016/j.ifacol.2022.11.022}
}
```

## Acknowledgements

The geodesic computation used in T3 is based on the code of P. Zhao et al.,
"Tube-certified trajectory tracking for nonlinear systems with robust control contraction metrics,"
*IEEE Robotics and Automation Letters*, 7(2):5528–5535, 2022
([robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube)). This work was supported by the Control
Systems Group, Eindhoven University of Technology.

## License

See [LICENSE](LICENSE).
