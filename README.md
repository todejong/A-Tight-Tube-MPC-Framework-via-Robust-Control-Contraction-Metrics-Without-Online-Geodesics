# A Tight Tube MPC Framework via Robust Control Contraction Metrics Without Online Geodesics

MATLAB code for the paper

> T. O. de Jong and M. Lazar, *A Tight Tube MPC Framework via Robust Control Contraction Metrics Without Online Geodesics*, 2026.

The code reproduces both numerical examples of Section VII: the pendulum (Table III, Fig. 3) and the omnidirectional robot with obstacles (Table IV, Fig. 4). Equation, problem and algorithm numbers in the code comments refer to the paper.

<p align="center">
  <img src="media/T2_robot_video.gif" width="540" alt="Homothetic tube MPC (T2) for the omnidirectional robot">
</p>

*Homothetic tube MPC (T2) for the omnidirectional robot of Section VII-C. At every time step, the nominal initial state is selected on the initialization line from the previous prediction to the measured state (35f). The tube is then propagated along the horizon by (35d), and the robot moves for one sampling period under the applied input. Full-resolution video: [`robot_tube_mpc_comparison/figures/T2_robot_video.mp4`](robot_tube_mpc_comparison/figures/T2_robot_video.mp4).*

## Idea in short

Tube MPC based on robust control contraction metrics (RCCMs) normally evaluates the feedback along a minimizing geodesic between the nominal and the true state, which is a nonconvex optimization problem at every time step. The paper shows the following:

- The robust contraction property (17) and the constraint tightening (15) hold along **any** piecewise C¹ curve, with the same constants as for geodesics (Theorem 1, Proposition 1).
- The nominal initial state is optimized along an **admissible initialization curve** (Definition 4) from the previously predicted state to the measured state, through a single scalar η_k in (22d). This gives recursive feasibility, constraint satisfaction and ISS of the true system (Theorems 2–4).
- All curves follow from **two energy comparisons with a straight line** (initialization rule (43), feedback rule (44)), so the MPC problem is the only optimization problem solved online (Algorithm 2).
- A **tightening-aware RCCM synthesis** (Problem 3) minimizes an upper bound on the constraint tightening.

## Repository structure

```
├── pendulum_tube_mpc_comparison/     Section VII-B, Table III, Fig. 3
│   ├── solve_contraction_inequality.m    RCCM synthesis, Problem 3 (SOS)          -> learned_rccm/rccm.mat
│   ├── terminal_set_computation.m        terminal ingredients, tightened constraints -> terminal_ingredients/
│   ├── terminal_set_computation_NMPC.m   terminal ingredients, original constraints  -> terminal_ingredients/
│   ├── T1_rigid_tube_example.m           T1: rigid tube, Problem 1 + Algorithm 2
│   ├── T2_homothetic_tube_example.m      T2: homothetic tube, Problem 2 + Algorithm 2
│   ├── T3_safi.m                         T3: discrete-time counterpart of [26] with online geodesics
│   ├── T4_nmpc_example.m                 T4: nominal NMPC
│   ├── make_tables.m                     prints Table III from plot_data/
│   ├── rccm_method/                      initialization/feedback rules (43), (44), tail (25)
│   ├── shared/                           Chebyshev curves, quadrature, propagation (53)-(55), input (56)
│   ├── hs_method/                        geodesic computation for T3 (pseudospectral method of [28])
│   ├── learned_rccm/, terminal_ingredients/, plot_data/, figures/
├── robot_tube_mpc_comparison/        Section VII-C, Table IV, Fig. 4
│   ├── learn_model.m                     SafEDMD bilinear Koopman model of [32]   -> learned_model/
│   ├── solve_contraction_inequality.m    RCCM synthesis, Problem 3 (constant W)   -> learned_rccm/rccm.mat
│   ├── terminal_set_computation*.m       terminal ingredients (tightened / original constraints)
│   ├── T1_rigid_tube_example.m           T1: rigid tube
│   ├── T2_homothetic_tube_example.m      T2: homothetic tube
│   ├── T3_tube_MPC_hs_published.m        T3: tube MPC of [32], reimplemented with its published certificates
│   ├── T4_NMPC_example.m                 T4: nominal NMPC
│   ├── make_tables.m                     prints Table IV from plot_data/
│   ├── make_video_T2.m                   renders figures/T2_robot_video.mp4
│   ├── hs_method/, shared/, learned_model/, learned_rccm/, terminal_ingredients/, plot_data/, figures/
└── media/T2_robot_video.gif          animation shown above
```

All offline results (`learned_model/`, `learned_rccm/`, `terminal_ingredients/`) and closed-loop results (`plot_data/`) are included. You can therefore run the T1–T4 scripts and `make_tables.m` directly, without redoing the offline design.

## Requirements

- MATLAB, with the Symbolic Math Toolbox and the Optimization Toolbox (`fmincon`, for the geodesics of T3 in the pendulum example).
- [CasADi](https://web.casadi.org/) with IPOPT, for all MPC problems. `import casadi.*` must work, so the folder that contains `+casadi` must be on the MATLAB path.
- The code of Zhao et al. [25], [robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube), placed **next to** the two example folders as `robust_ccm_tube-master/`. It provides `clencurt` and `compute_cheby`, and is used for a startup check against `RiemannEnergy`.
- Only for the offline design (`solve_contraction_inequality.m`, `terminal_set_computation*.m`): [YALMIP](https://yalmip.github.io/) with MOSEK, MPT3, and the [sNMPC toolbox](https://github.com/mlazar04/sNMPC) [47]. Download sNMPC as a zip and place the unzipped folder `sNMPC-main/` **next to** the two example folders. The scripts add `../sNMPC-main/sNMPC_Toolbox` to the path.

The expected folder layout is:

```
your_folder/
├── pendulum_tube_mpc_comparison/
├── robot_tube_mpc_comparison/
├── robust_ccm_tube-master/     code of [25] (needed for all scripts)
└── sNMPC-main/                 sNMPC toolbox [47] (only for terminal_set_computation*.m)
```

## Reproducing the results

Run all scripts from inside their own folder.

**Pendulum (Section VII-B):**

1. *(optional, offline)* `solve_contraction_inequality.m`, then `terminal_set_computation.m` and `terminal_set_computation_NMPC.m`.
2. `T1_rigid_tube_example.m`, `T2_homothetic_tube_example.m`, `T3_safi.m`, `T4_nmpc_example.m`. Each script saves its result to `plot_data/` and its figures to `figures/` (Fig. 3).
3. `make_tables.m` prints Table III. This includes the quadrature and interpolation errors (48).

**Omnidirectional robot (Section VII-C):**

1. *(optional, offline)* `learn_model.m`, `solve_contraction_inequality.m`, `terminal_set_computation.m`, `terminal_set_computation_NMPC.m`.
2. `T1_rigid_tube_example.m`, `T2_homothetic_tube_example.m`, `T3_tube_MPC_hs_published.m`, `T4_NMPC_example.m` (Fig. 4).
3. `make_tables.m` prints Table IV. `make_video_T2.m` renders the video above.

Computation times depend on the computer and its load. The times in the paper were measured in MATLAB on a single machine.

## Where to find the paper in the code

| Paper | Code |
|---|---|
| Problem 1 (22), rigid tube | `T1_rigid_tube_example.m` |
| Problem 2 (35), homothetic tube; (36) at k = 0 | `T2_homothetic_tube_example.m` |
| Problem 3 (38), tightening-aware RCCM synthesis; Remark 1 constants | `solve_contraction_inequality.m` |
| Remark 2, initialization at k = 0 | `T1_*.m`, `T2_*.m` (k = 0 branch) |
| Algorithm 2, online geodesic-free tube MPC | closed loop in `T1_*.m`, `T2_*.m` |
| Disturbance reconstruction (42) | `T1_*.m`, `T2_*.m` |
| Propagated curve (16) at the nodes (53), (54); Hermite interpolation (55) | `shared/curve_propagate.m` |
| Initialization rule (43), feedback rule (44) | `rccm_method/energy_rule.m` |
| Tail (25) | `rccm_method/curve_tail.m` |
| Input curve (26b) and applied input (26c), evaluated by (56) | `shared/feedback_input.m`, `shared/input_curve.m` |
| Chebyshev curves (51), energy quadrature (52) | `shared/cheb_basis.m`, `shared/curve_energy.m`, `shared/setup_curves.m` |
| Straight line (40) | `shared/curve_line.m`; robot: `shared/feedback_line.m` |
| Errors e_init, e_E, e_ip, e_u (48) | `T1_*.m`, `T2_*.m`, `rccm_method/propagated_energy_ref.m`, `make_tables.m` |

References in square brackets in the code use the numbering of the paper's reference list. For example, [25] is Zhao et al., [26] is Sasfi et al., [28] is Leung and Manchester, [32] is Higuchi and Sato, [47] is the sNMPC toolbox and [48] is SafEDMD.

## Main results

| | T1 rigid | T2 homothetic | T3 | T4 NMPC |
|---|---|---|---|---|
| **Pendulum:** largest state tightening ω [%] | 5.6 | 5.6 | 15.9 ([26]) | 0 |
| **Pendulum:** cost J_cl | 6270.02 | 6208.94 | 6277.60 | 6156.37 (violates constraints) |
| **Pendulum:** total time per step, median [ms] | 17.42 | 30.06 | 120.07 | 10.88 |
| **Robot:** obstacle enlargement [cm] | 4.28 | 4.28 | 9.55 ([32]) | 0 |
| **Robot:** cost J_cl | 40.73 | 38.72 | 64.32 | 38.46 (collides) |
| **Robot:** MPC time per step, median [ms] | 22.0 | 30.8 | 103.0 | 13.9 |

See Tables III and IV of the paper for all values.

## Citation

```bibtex
@misc{deJong2026tight,
  author = {de Jong, Thomas O. and Lazar, Mircea},
  title  = {A Tight Tube {MPC} Framework via Robust Control Contraction Metrics Without Online Geodesics},
  year   = {2026},
  note   = {arXiv preprint}
}
```

## Contact

Thomas O. de Jong (t.o.d.jong@tue.nl) and Mircea Lazar (m.lazar@tue.nl), Control Systems Group, Department of Electrical Engineering, Eindhoven University of Technology.
