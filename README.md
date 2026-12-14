# A Tight Tube MPC Framework via Robust Control Contraction Metrics Without Online Geodesics

MATLAB code for the paper

> T. O. de Jong and M. Lazar, *A Tight Tube MPC Framework via Robust Control Contraction Metrics Without Online Geodesics*, arXiv:2612.14738, 2026. [[arXiv]](https://arxiv.org/abs/2612.14738)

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
│   ├── learn_model.m                     SafEDMD [48] bilinear Koopman model, as in [32] -> learned_model/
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
- The code of [25], [robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube), placed **next to** the two example folders as `robust_ccm_tube-master/`. It provides `clencurt` and `compute_cheby`, and is used for a startup check against `RiemannEnergy`.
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
3. `make_tables.m` prints Table III, including the quadrature errors (48).

**Omnidirectional robot (Section VII-C):**

1. *(optional, offline)* `learn_model.m`, `solve_contraction_inequality.m`, `terminal_set_computation.m`, `terminal_set_computation_NMPC.m`.
2. `T1_rigid_tube_example.m`, `T2_homothetic_tube_example.m`, `T3_tube_MPC_hs_published.m`, `T4_NMPC_example.m` (Fig. 4).
3. `make_tables.m` prints Table IV. `make_video_T2.m` renders the video above.

Computation times depend on the computer and its load. The times in the paper were measured in MATLAB on a single machine.

## Citation

If you use this code, please cite:

```bibtex
@misc{dejong2026tighttubempcframework,
      title={A Tight Tube MPC Framework via Robust Control Contraction Metrics Without Online Geodesics},
      author={Thomas O. de Jong and Mircea Lazar},
      year={2026},
      eprint={2612.14738},
      archivePrefix={arXiv},
      primaryClass={math.OC},
      url={https://arxiv.org/abs/2612.14738},
}
```

## References

Numbers in square brackets in the code comments refer to the reference list of the paper. The works that the code uses or builds on are:

- [25] P. Zhao, A. Lakshmanan, K. Ackerman, A. Gahlawat, M. Pavone, and N. Hovakimyan, "Tube-certified trajectory tracking for nonlinear systems with robust control contraction metrics," *IEEE Robotics and Automation Letters*, vol. 7, no. 2, pp. 5528–5535, 2022. Code: [robust_ccm_tube](https://github.com/boranzhao/robust_ccm_tube).
- [26] A. Sasfi, M. N. Zeilinger, and J. Köhler, "Robust adaptive MPC using control contraction metrics," *Automatica*, 2023.
- [28] K. Leung and I. R. Manchester, "Nonlinear stabilization via control contraction metrics: A pseudospectral approach for computing geodesics," in *Proc. American Control Conference (ACC)*, 2017.
- [32] Y. Higuchi and K. Sato, "Contraction-based model predictive control using bilinear Koopman realizations with proportional error bounds," arXiv:2609.34844, 2026.
- [47] M. Eyüboğlu and M. Lazar, "sNMPC: A Matlab toolbox for computing stabilizing terminal costs and sets," *IFAC-PapersOnLine*, 2022. Code: [sNMPC](https://github.com/mlazar04/sNMPC).
- [48] R. Strässer, M. Schaller, K. Worthmann, J. Berberich, and F. Allgöwer, "SafEDMD: A Koopman-based data-driven controller design framework for nonlinear dynamical systems," arXiv:2402.03145.

## Contact

Thomas O. de Jong (t.o.d.jong@tue.nl) and Mircea Lazar (m.lazar@tue.nl), Control Systems Group, Department of Electrical Engineering, Eindhoven University of Technology.
