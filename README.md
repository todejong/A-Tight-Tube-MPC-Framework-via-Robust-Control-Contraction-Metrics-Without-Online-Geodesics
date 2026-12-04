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

## Repository structure

```
./
├── pendulum_tube_mpc_comparison/   pendulum example (Section VII-B)
├── robot_tube_mpc_comparison/      omnidirectional robot example (Section VII-C)
├── sNMPC-main/                     download separately, see Setup
└── robust_ccm_tube-master/         download separately, see Setup
```

## Setup

1. Install:
   - MATLAB with the Symbolic Math Toolbox and the Optimization Toolbox
   - [CasADi](https://web.casadi.org/) (includes IPOPT for the MPC problems)
   - [YALMIP](https://yalmip.github.io/) and [MOSEK](https://www.mosek.com/) (academic licenses are free)
   - [MPT3](https://www.mpt3.org/) (needed by the sNMPC toolbox)
   - an IPOPT interface that YALMIP can call, used by the terminal-set scripts (CasADi's IPOPT cannot be
     used by YALMIP)
2. Download these two repositories with Code → Download ZIP, and unzip them in the root of this
   repository. Keep the default folder names:
   - [sNMPC](https://github.com/mlazar04/sNMPC) → `sNMPC-main/`
   - [robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube) → `robust_ccm_tube-master/`
3. Run every script from inside its example folder. The scripts add all required folders to the MATLAB
   path themselves. Restart MATLAB, or run `restoredefaultpath` and add CasADi, YALMIP, MOSEK and MPT3
   again, when you switch between the two examples.

Precomputed models, metrics, terminal ingredients and results are included. You can therefore run the
closed-loop scripts and `make_tables.m` directly, without repeating the offline design.

## Pendulum (Section VII-B)

A full rotation of a torque-actuated pendulum from hanging down to upright. The prediction model replaces
sin θ with a fifth-order odd polynomial, and the resulting model mismatch is handled as a bounded
disturbance. The metric is state-dependent, so this example shows the computational benefit of the
geodesic-free implementation.

| Scheme | Description | Script |
|---|---|---|
| **T1** | Rigid tube MPC (Problem 1, Algorithm 2) | `rigid_tube_example.m` |
| **T2** | Homothetic tube MPC (Problem 2, Algorithm 2) | `homothetic_tube_example.m` |
| **T3** | Discrete-time counterpart of the homothetic tube MPC of Sasfi et al. (2023), with geodesic feedback | `T3_safi.m` |
| **NMPC** | Nominal NMPC, same model, cost and horizon, without tube or tightening | `nmpc_example.m` |

Run order, from inside `pendulum_tube_mpc_comparison/`:

```matlab
solve_contraction_inequality      % RCCM synthesis (Problem 3, SOS)   -> learned_rccm/
terminal_set_computation          % terminal ingredients for T1, T2   -> terminal_ingredients/
terminal_set_computation_NMPC     % terminal ingredients for the NMPC
rigid_tube_example                % T1
homothetic_tube_example           % T2
T3_safi                           % T3
nmpc_example                      % NMPC
make_tables                       % prints the table rows of the paper
```

```
pendulum_tube_mpc_comparison/
├── shared/                 curve, energy and feedback routines used by all schemes
├── rccm_method/            routines of Algorithm 2 (T1, T2): energy rules, tail of the curve
├── hs_method/              geodesic computation (T3)
├── learned_rccm/           synthesized metric and feedback
├── terminal_ingredients/   terminal costs, sets and control laws
├── plot_data/              saved closed-loop results and computation times
└── figures/                figures of the paper
```

## Omnidirectional robot (Section VII-C)

Obstacle avoidance with a bilinear Koopman model learned with SafEDMD, compared against Higuchi & Sato
(2026). The metric is constant, so all curves of Algorithm 2 are straight lines.

| Scheme | Description | Script |
|---|---|---|
| **T1** | Rigid tube MPC (Problem 1, Algorithm 2) | `rigid_tube_example.m` |
| **T2** | Homothetic tube MPC (Problem 2, Algorithm 2) | `homothetic_tube_example.m` |
| **T3** | Higuchi & Sato as published (their metric, feedback and constants), labelled T4 in the code | `tube_MPC_hs_published.m` |
| **NMPC** | Nominal NMPC, same model, cost and horizon, without tube or tightening | `nmpc_example.m` |

Run order, from inside `robot_tube_mpc_comparison/`:

```matlab
learn_model                       % SafEDMD model and disturbance bound  -> learned_model/
solve_contraction_inequality      % RCCM synthesis (Problem 3, SOS)      -> learned_rccm/
terminal_set_computation          % terminal ingredients for T1, T2      -> terminal_ingredients/
terminal_set_computation_NMPC     % terminal ingredients for the NMPC
rigid_tube_example                % T1
homothetic_tube_example           % T2
tube_MPC_hs_published             % Higuchi & Sato
nmpc_example                      % NMPC
make_tables                       % prints the table rows of the paper
```

```
robot_tube_mpc_comparison/
├── shared/                 model, feedback and plotting routines used by all schemes
├── hs_method/              metric and constants of Higuchi & Sato
├── learned_model/          learned Koopman model
├── learned_rccm/           synthesized metric and feedback
├── terminal_ingredients/   terminal costs, sets and control laws
├── plot_data/              saved closed-loop results and computation times
└── figures/                figures of the paper
```

## Third-party code

The following files are used unchanged, directly from the downloaded repositories:

| Repository | File | Used for |
|---|---|---|
| sNMPC | `sNMPC_Toolbox/get_ABHessian.m`, `solve_LMIs.m`, `solve_nlp_bisection.m` | terminal ingredients (both examples) |
| robust_ccm_tube | `utilities/clencurt.m` | quadrature nodes and weights (both examples) |
| robust_ccm_tube | `utilities/compute_cheby.m` | Chebyshev basis (pendulum) |
| robust_ccm_tube | `rccm/control_law_online/RiemannEnergy.m`, `energyGradient.m` | reference values for the startup checks (pendulum) |

Our own code that is based on robust_ccm_tube:
- `shared/curve_energy.m` and `hs_method/geodesic_energy.m` (pendulum) are vectorized versions of
  `RiemannEnergy.m` and `energyGradient.m`.
- `hs_method/geodesic_setup.m` and `geodesic_feedback.m` (pendulum) follow
  `set_opt_prob_for_geodesic_computation.m` and `ccm_law.m`.

At startup, the scripts check that these versions give the same values as the originals.

In the robot example, sNMPC computes the terminal control law, the terminal cost and the shape of the
terminal set. The level of the terminal set is then enlarged as far as the constraints, the obstacles and
the decrease condition allow; the decrease condition is checked on a grid.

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

The quadrature, the Chebyshev basis and the geodesic computation use the code of P. Zhao et al.,
"Tube-certified trajectory tracking for nonlinear systems with robust control contraction metrics,"
*IEEE Robotics and Automation Letters*, 7(2):5528–5535, 2022
([robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube)). This work was supported by the Control
Systems Group, Eindhoven University of Technology.

## License

See [LICENSE](LICENSE).
