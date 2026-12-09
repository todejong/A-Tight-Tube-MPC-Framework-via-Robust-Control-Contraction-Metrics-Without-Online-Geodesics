function geo = geodesic_setup(CV, W_fcn, dW_dxi_fcn)
% Higuchi-Sato, geodesic problem as in set_opt_prob_for_geodesic_computation.m of Zhao et al.:
% minimize the energy over the coefficients c, with gamma(0) = x_nom and gamma(1) = x, solved by fmincon with
% their options. Degree N_gamma (same as RCCM), geodesic grid with 2 N_gamma + 1 nodes (exact minimized energy
% for constant M, no aliasing). The objective is the vectorized geodesic_energy, checked here against
% RiemannEnergy and energyGradient of Zhao et al.
nx = CV.nx;  D = CV.N_gamma;  N = CV.Ng;
geo.n = nx;  geo.D = D;
geo.nlprob.objective = @(c) geodesic_energy(c, CV);
geo.nlprob.Aeq   = sparse([kron(eye(nx), CV.Tg(:,1)'); kron(eye(nx), ones(1, D+1))]);   % gamma(0), gamma(1)
geo.nlprob.beq   = zeros(2*nx, 1);
geo.nlprob.Aineq = [];  geo.nlprob.bineq = [];  geo.nlprob.nonlcon = [];
geo.nlprob.lb    = -20*ones(nx*(D+1), 1);  geo.nlprob.ub = 20*ones(nx*(D+1), 1);
geo.nlprob.solver  = 'fmincon';
geo.nlprob.options = optimoptions(@fmincon, 'Display', 'off', 'HessianApproximation', 'lbfgs', ...
    'MaxIterations', 500, 'SpecifyObjectiveGradient', true, 'CheckGradients', false, ...
    'OptimalityTolerance', 1e-10, 'FunctionTolerance', 1e-4, 'FunValCheck', 'on', 'StepTolerance', 1e-8);

% check against the code of Zhao et al.
C_t = zeros(nx, D+1);  C_t(:,1) = [0.8; -0.3];  C_t(:,2) = [0.4; 0.7];  C_t(:,3) = [0.1; -0.2];
c_t = reshape(C_t.', [], 1);
[E_t, g_t] = geodesic_energy(c_t, CV);
E_z = RiemannEnergy(c_t, nx, D, N, CV.Tg, CV.Tdg, CV.w_g, W_fcn);
g_z = energyGradient(c_t, nx, D, N, CV.Tg, CV.Tdg, CV.w_g, W_fcn, dW_dxi_fcn);
if abs(E_t - E_z) > 1e-10*E_z || norm(g_t - g_z(:)) > 1e-8*max(1, norm(g_z))
    error('geodesic_energy does not match RiemannEnergy / energyGradient');
end
end
