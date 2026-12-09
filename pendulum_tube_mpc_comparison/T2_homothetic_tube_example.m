close all; clear all; clc;
import casadi.*                          % CasADi must be on the path (parent folder of +casadi)

% T2: proposed RCCM tube MPC with a HOMOTHETIC tube (Problem 2), geodesic-free (Algorithm 2)
tag = 'T2_homothetic';
addpath('learned_rccm');                 % polymat_eval (used inside W_fun, Y_fun)
addpath(fullfile('..', 'robust_ccm_tube-master', 'utilities'));            % clencurt, compute_cheby [25]
addpath(fullfile('..', 'robust_ccm_tube-master', 'rccm', 'control_law_online'));   % RiemannEnergy [25], startup check only
addpath('shared');                       % functions used by ALL schemes
addpath('rccm_method');                  % functions of Algorithm 2 only (T1, T2)
load(fullfile('learned_rccm', 'rccm.mat'));   % W_fun, Y_fun, K_fun, M_fun, f_hat, f_nl, A_num, delta_max, cx_rows, cu_rows, m_bar, ...
TI = load(fullfile('terminal_ingredients', 'terminal_ingredients.mat'));   % terminal set for tightening c_j*delta_max
P_set = TI.P_set;  P_f = TI.P_f;  K_T = TI.K;

%% MPC setup (CasADi + IPOPT)
N      = 40;      % prediction horizon, N Ts = 1.33 s
Q      = diag([1 10]);     % weights on [omega; theta]
R      = 0.1;
nx     = 2;
nu     = 1;

theta_r = pi;                          % reference angle [rad]
x_ref   = [0; theta_r];
u_ref   = 0;       % steady-state input of the nominal model (Assumption 3)

alpha  = beta;                                    % contraction rate
Gam    = alpha*delta_max^2;                       % b_w = max_{w in W} w' D w, since delta_max^2 = b_w / alpha (20)
c_x    = cx_rows(:)/delta_max;                    % c^x_j (Remark 1)
c_u    = cu_rows(:)/delta_max;                    % c^u_j (Remark 1)
d_min  = 1e-3*delta_max;                          % delta_0 >= d_min, numerical only: avoids the nonsmooth point delta_0 = 0 in (35e), (36)
grow   = @(d) sqrt((1 - alpha)*d.^2 + Gam);       % tube dynamics (35d), only for the warm start

% ---- check that the terminal set lies in the tightened constraints (Assumptions 7, 8(i))
Pset_inv = inv(P_set);
marg_x = L_x*x_ref + sqrt(diag(L_x*Pset_inv*L_x'))               + cx_rows - 1;   % <= 0 required
marg_u = L_u*u_ref + sqrt(diag(L_u*K_T*Pset_inv*K_T'*L_u'))      + cu_rows - 1;   % <= 0 required
fprintf('terminal set check: max state margin %.4f, max input margin %.4f (<= 0 required)\n', ...
        max(marg_x), max(marg_u));
if any(marg_x > 0) || any(marg_u > 0)
    warning(['The terminal set X_T does not lie in the tightened constraints for this metric: ', ...
             'recompute the terminal ingredients with the new cx_rows, cu_rows.']);
end

%% Curves, quadrature grids and metric: shared/setup_curves.m, the SAME for all schemes
% All curves are gamma(s) = C T(s), Chebyshev T_0..T_{N_gamma}(2s-1), N_gamma = 2 N_w + 1 (same degree for all).
N_w = 20;                                               % N_w + 1 quadrature nodes per curve (Appendix B)
CV = setup_curves(N_w, W_fun, Y_fun, K_fun, A_num, f_hat, p_fun, dp_fun, th_dom);   % quadrature nodes s_q and weights (App. B), Chebyshev basis (51), T_bar^{-1} (55), metric
N_gamma = CV.N_gamma;   Tm = CV.Tm;   Tdm = CV.Tdm;     % curve degree; basis and its derivative at the nodes
E_ref = @(C) curve_energy(C, CV.T_ref, CV.Td_ref, CV.w_ref, CV);   % "exact" energy on a fine grid, only to measure e_E (48)
CVr   = CV;  CVr.T_u = CV.T_ref;  CVr.Td_u = CV.Td_ref;  CVr.w_u = CV.w_ref;   % "exact" input on a fine grid, only to measure e_u (48)

%% MPC problem (CasADi): decision vector z = [X(:); U(:); s; D(:)], s = eta_k, D = delta_k  (s only for k >= 1)
X     = SX.sym('X', nx, N+1);          % nominal states  x_bar_{i|k}
U     = SX.sym('U', nu, N);            % nominal inputs  u_bar_{i|k}
s_var = SX.sym('s', 1, 1);             % eta_k in (35f): x_bar_{0|k} = gamma_k^init(eta_k), eta_k in [0,1]
C_p   = SX.sym('C', nx*(N_gamma+1), 1);% parameter: coefficients of gamma_k^init (x_bar*_{1|k-1} -> x_k)
x0_p  = SX.sym('x0', nx, 1);           % parameter for k = 0: measured state x_0
D     = SX.sym('D', 1, N);             % tube sizes delta_k = col(delta_{0|k}, ..., delta_{N-1|k})
E_p   = SX.sym('E', 1, 1);             % parameter: energy E(gamma_k^init) in (35e)

obj  = 0;
g_eq = {};                              % equality constraints  (= 0)
g_in = {};                              % inequality constraints (<= 0)

for i = 1:N   % build the MPC problem (Problem 2)
    obj = obj + (X(:,i)-x_ref)'*Q*(X(:,i)-x_ref) + (U(:,i)-u_ref)'*R*(U(:,i)-u_ref);   % stage cost
    g_eq{end+1} = X(:,i+1) - f_hat(X(:,i),U(:,i));   % nominal dynamics (35a)
    g_in{end+1} = L_u*U(:,i) - 1 + c_u*D(i);         % input constraints tightened with tube delta_i|k (35b)
    g_in{end+1} = L_x*X(:,i) - 1 + c_x*D(i);         % state constraints tightened with tube delta_i|k (35c)
end
for i = 1:N-1
    g_eq{end+1} = D(i+1)^2 - (1 - alpha)*D(i)^2 - Gam;   % tube dynamics (35d), Gam = b_w
end

g_in{end+1} = (X(:,N+1)-x_ref)'*P_set*(X(:,N+1)-x_ref) - 1;        % terminal set (35g)
obj = obj + (X(:,N+1)-x_ref)'*P_f*(X(:,N+1)-x_ref);                % terminal cost

obj_scale = max([eig(P_f); eig(Q); R]);                        % normalize: same minimizer, better conditioning
obj       = obj / obj_scale;

g_eq = vertcat(g_eq{:});   n_eq = size(g_eq, 1);
g_in = vertcat(g_in{:});   n_in = size(g_in, 1);

nz_xu = nx*(N+1) + nu*N;                       % number of state/input decision variables
iX    = reshape(1:nx*(N+1), nx, N+1);          % indices of X in z
iU    = nx*(N+1) + reshape(1:nu*N, nu, N);     % indices of U in z
iS    = nz_xu + 1;                             % index of s in z (k >= 1)
iD    = nz_xu + 1 + (1:N);                     % indices of D in z (k >= 1)
iD0   = nz_xu + (1:N);                         % indices of D in z (k = 0, no s)
getX  = @(z) reshape(z(iX(:)), nx, N+1);       % X from the solution vector, always nx x (N+1)
getU  = @(z) reshape(z(iU(:)), nu, N);         % U from the solution vector, always nu x N

opts_c = struct;
opts_c.print_time           = false;
opts_c.ipopt.print_level    = 0;               % no IPOPT output
opts_c.ipopt.sb             = 'yes';           % no IPOPT banner
opts_c.ipopt.max_iter       = 500;
opts_c.ipopt.tol            = 1e-6;
opts_c.ipopt.constr_viol_tol = 1e-8;

% k >= 1: (35f) x_bar_{0|k} = gamma_k^init(eta_k), eta_k in [0,1], and initial tube (35e)
C_mat   = reshape(C_p, nx, N_gamma+1);
g_init  = X(:,1) - C_mat*cheb_T_cas(s_var, N_gamma);
g_d0    = D(1)^2 - (1 - s_var)*E_p - d_min^2;                        % initial tube (35e), + d_min^2
nlp_k   = struct('x', [X(:); U(:); s_var; D(:)], 'f', obj, 'g', [g_eq; g_init; g_d0; g_in], 'p', [C_p; E_p]);
solver  = nlpsol('solver_k', 'ipopt', nlp_k, opts_c);
lbg_k   = [zeros(n_eq + nx + 1, 1); -inf(n_in, 1)];
ubg_k   = zeros(n_eq + nx + 1 + n_in, 1);
lbz_k   = [-inf(nz_xu, 1); 0; zeros(N, 1)];
ubz_k   = [ inf(nz_xu, 1); 1;  inf(N, 1)];

% k = 0: (35e), (35f) replaced by (36), ||x_bar_{0|0} - x_0||^2 <= delta_max^2 / m_bar (Remark 2)
g_0e    = D(1)^2 - m_bar*(X(:,1)-x0_p)'*(X(:,1)-x0_p) - d_min^2;     % initial tube (36), + d_min^2
g_0i    = m_bar*(X(:,1)-x0_p)'*(X(:,1)-x0_p) - delta_max^2;          % ||x_bar_0 - x_0||^2 <= delta_max^2/m_bar
nlp_0   = struct('x', [X(:); U(:); D(:)], 'f', obj, 'g', [g_eq; g_0e; g_in; g_0i], 'p', x0_p);
solver0 = nlpsol('solver_0', 'ipopt', nlp_0, opts_c);
lbg_0   = [zeros(n_eq + 1, 1); -inf(n_in + 1, 1)];
ubg_0   = zeros(n_eq + 1 + n_in + 1, 1);
lbz_0   = [-inf(nz_xu, 1); zeros(N, 1)];
ubz_0   =   inf(nz_xu + N, 1);

%% Warm-up of the online curve operations (first-call compilation not timed; same in all scripts)
C_test = curve_line([0.5; -1], [1.2; 0.4], CV);
for r = 1:5
    u_t    = feedback_input(C_test, 0, CV);
    Gu_t   = input_curve(C_test, 0, u_t, CV);
    C_ip_t = curve_propagate(C_test*Tm, C_test*Tdm, Gu_t, [0.01; 0], CV);
    C_k_t = energy_rule(C_ip_t, C_ip_t*Tm(:,1), C_ip_t*Tm(:,end), CV);
    C_tail_t = curve_tail(C_k_t, 0.3, CV);
    energy_rule(C_tail_t, C_tail_t*Tm(:,1), C_tail_t*Tm(:,end), CV);
end

%% Closed-loop simulation on the nonlinear system
Tsim = round(5/Ts);        % 5 s
xk   = [0; -pi];
Xlog    = zeros(nx, Tsim+1);  Xlog(:,1) = xk;   % true state
Xbarlog = zeros(nx, Tsim);                      % nominal initial state x_bar*_{0|k}
Ulog    = zeros(nu, Tsim);                      % applied input
Ubarlog = zeros(nu, Tsim);                      % nominal input u_bar*_{0|k}
% approximation errors (accuracy checks only, not timed); E = exact energy (reference grid), Ehat = quadrature
err_fb   = nan(1, Tsim);   % |E(gamma_k)      - Ehat(gamma_k)|      / delta_max^2
err_u    = nan(1, Tsim);   % |u_k - gamma^u_k(1)| / u_max  (gamma^u_k(1): exact input integral)
err_init = nan(1, Tsim);   % |E(gamma^init_k) - Ehat(gamma^init_k)| / delta_max^2  (k >= 1)
err_ip   = nan(1, Tsim);   % |E(gamma^ip_k)   - E(gamma^p_k)|       / delta_max^2  (Hermite interpolation, k >= 1)
D0log   = zeros(1, Tsim);                       % tube size delta*_{0|k}
% computation times per step [s] (for the paper table)
t_prop  = nan(1, Tsim);   % propagation of gamma_p incl. Hermite interpolation
t_init  = nan(1, Tsim);   % initialization rule (energy comparison)
t_solve = nan(1, Tsim);   % solving Problem 2
t_tail  = nan(1, Tsim);   % tail gamma_tail
t_fb    = nan(1, Tsim);   % feedback rule (energy comparison)
t_input = nan(1, Tsim);   % input curve and u_k
for k = 1:Tsim                                  % MATLAB k = 1 is paper time k = 0
    disp('step = ' + string(k) + '/' + string(Tsim))

    if k == 1
        %% k = 0: initialization of Remark 2 with initial tube (36)
        d_g = zeros(1, N);  d_g(1) = d_min;   for i = 2:N, d_g(i) = grow(d_g(i-1)); end
        z_guess = zeros(nz_xu + N, 1);
        z_guess(iX(:)) = repmat(xk, N+1, 1);                         % initial guess: constant state, zero input
        z_guess(iD0)   = d_g;
        t0 = tic;
        sol_k = solver0('x0', z_guess, 'p', xk, 'lbx', lbz_0, 'ubx', ubz_0, 'lbg', lbg_0, 'ubg', ubg_0);   % Problem 2 at k = 0
        t_solve(k) = toc(t0);
        st = solver0.stats();
        if ~st.success
            error('MPC problem at k = %d: %s', k, st.return_status);
        end
        z_opt     = full(sol_k.x);
        X_opt     = getX(z_opt);
        U_opt     = getU(z_opt);
        ubar      = U_opt(:,1);
        xbar      = X_opt(:,1);
        xbar_plus = X_opt(:,2);
        D_opt     = z_opt(iD0)';                % optimal tube delta*_{0|0}, ..., delta*_{N-1|0}
        C_fb      = curve_line(xbar, xk, CV);   % feedback curve gamma_0: line x_bar*_{0|0} -> x_0 (Remark 2)
    else
        %% Propagate: gamma^p_k (16) at the nodes (53)-(54), Hermite interpolation (55)
        t0 = tic;
        w_prev = xk - f_hat(x_prev, u_prev);                              % disturbance from the measurement (42)
        C_ip   = curve_propagate(G_prev, dG_prev, Gu_prev, w_prev, CV);   % (53)-(55)
        t_prop(k) = toc(t0);

        %% Initialization rule (43): gamma^p_k or the line, whichever has less energy
        t0 = tic;
        [C_k, E_init] = energy_rule(C_ip, xbar_plus, xk, CV); % line x_bar*_{1|k-1} -> x_k; E_init enters (35e)
        t_init(k) = toc(t0);

        %% Solve Problem 2
        % warm start at the shifted previous solution with eta_k = 0 (x_bar_{0|k} = x_bar*_{1|k-1}, Theorem 2)
        d_g = zeros(1, N);  d_g(1) = sqrt(E_init + d_min^2);  for i = 2:N, d_g(i) = grow(d_g(i-1)); end
        z_guess = zeros(nz_xu + 1 + N, 1);
        z_guess(iX(:)) = reshape([X_opt(:,2:end), X_opt(:,end)], [], 1);
        z_guess(iU(:)) = reshape([U_opt(:,2:end), U_opt(:,end)], [], 1);
        z_guess(iS) = 0;
        z_guess(iD) = d_g;
        t0 = tic;
        sol_k = solver('x0', z_guess, 'p', [C_k(:); E_init], 'lbx', lbz_k, 'ubx', ubz_k, ...
                       'lbg', lbg_k, 'ubg', ubg_k);                        % Problem 2 at k >= 1
        t_solve(k) = toc(t0);
        st = solver.stats();
        if ~st.success
            error('MPC problem at k = %d: %s', k, st.return_status);
        end
        z_opt     = full(sol_k.x);
        X_opt     = getX(z_opt);
        U_opt     = getU(z_opt);
        ubar      = U_opt(:,1);
        xbar      = X_opt(:,1);
        xbar_plus = X_opt(:,2);
        s_opt     = min(max(z_opt(iS), 0), 1);                            % eta*_k
        D_opt     = z_opt(iD)';                                           % optimal tube delta*_{0|k}, ..., delta*_{N-1|k}

        %% Tail (25): part of gamma^init_k from x_bar*_{0|k} to x_k, phi(s) = eta*_k + s(1 - eta*_k)
        t0 = tic;
        C_tail = curve_tail(C_k, s_opt, CV);
        t_tail(k) = toc(t0);

        %% Feedback rule (44): tail or the line, whichever has less energy
        t0 = tic;
        C_fb = energy_rule(C_tail, xbar, xk, CV);         % line x_bar*_{0|k} -> x_k
        t_fb(k) = toc(t0);
    end

    %% Input curve (26b) at the nodes and applied input (26c), evaluated by (56)
    t0 = tic;
    uk = feedback_input(C_fb, ubar, CV);          % u_k (26c), (56b)
    Gu = input_curve(C_fb, ubar, uk, CV);         % gamma^u_k (26b), (56a) at the nodes (for the next propagation)
    t_input(k) = toc(t0);

    E_fb    = curve_energy(C_fb, Tm, Tdm, CV.w, CV);   % energy on the Hermite grid (own quadrature)
    err_fb(k)   = abs(E_ref(C_fb) - E_fb)/delta_max^2;                     % accuracy check (not timed)
    err_u(k)    = abs(uk - feedback_input(C_fb, ubar, CVr))/u_max;         % exact input on the reference grid
    if k > 1
        err_init(k) = abs(E_ref(C_k) - curve_energy(C_k, Tm, Tdm, CV.w, CV))/delta_max^2;   % initialization curve
        err_ip(k)   = abs(E_ref(C_ip) - propagated_energy_ref(C_prev, ubar_prev, u_prev, w_prev, CV))/delta_max^2;   % Hermite interpolation
    end

    Xbarlog(:,k) = xbar;
    Ubarlog(:,k) = ubar;
    D0log(k)     = D_opt(1);
    Ulog(:,k)    = uk;

    %% Store gamma_k(s_q), gamma_k'(s_q), gamma_k^u(s_q) and x_bar*_{1|k} (xbar_plus)
    G_prev  = C_fb*Tm;
    dG_prev = C_fb*Tdm;
    Gu_prev = Gu;
    x_prev  = xk;
    u_prev  = uk;
    C_prev    = C_fb;    % feedback curve and nominal input of time k, only for the accuracy check err_ip
    ubar_prev = ubar;

    xk          = f_nl(xk, uk);
    Xlog(:,k+1) = xk;
end

% ---- accumulated closed-loop cost on the TRUE trajectory (same stage cost for all schemes) ----
J_cl = 0;
for k = 1:Tsim
    J_cl = J_cl + (Xlog(:,k)-x_ref)'*Q*(Xlog(:,k)-x_ref) + (Ulog(:,k)-u_ref)'*R*(Ulog(:,k)-u_ref);
end

%% ===================== Figures: phase plane and input (panel (b) of the comparison) =====================
d_cl = max(D0log);                                              % largest current tube delta*_{0|k} along the closed loop
cB = [0.30 0.55 0.85];  cR = [0.85 0.33 0.10];  cO = [0.95 0.55 0.10];  cG = [0.20 0.60 0.30];
circ  = [cos(linspace(0,2*pi,100)); sin(linspace(0,2*pi,100))];
kTube = 1:round(0.2/Ts):Tsim;                                   % one tube every 0.2 s

% phase plane
fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 3.2]);  hold on; box on; grid on
e = x_ref + sqrtm(inv(P_set))*circ;  fill(e(2,:), e(1,:), cG, 'FaceAlpha', 0.25, 'EdgeColor', cG)   % terminal set
tubeEll = cell(1, numel(kTube));
for i = 1:numel(kTube)
    k = kTube(i);
    tubeEll{i} = Xbarlog(:,k) + D0log(k)*sqrtm(W_fun(Xbarlog(2,k)))*circ;    % metric frozen (visualization)
    fill(tubeEll{i}(2,:), tubeEll{i}(1,:), cB, 'FaceAlpha', 0.15, 'EdgeColor', cB)
end
plot(Xbarlog(2,:), Xbarlog(1,:), 'Color', cB)                    % nominal state
plot(Xlog(2,:), Xlog(1,:), 'Color', cR)                          % true state
plot(Xlog(2,1), Xlog(1,1), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 4)
xline([-1 1]*th_max, 'r--');  yline([-1 1]*om_max, 'r--')        % constraints
xline([-1 1]*th_max*(1 - c_x(3)*d_cl), ':', 'Color', cO)        % tightened constraints at max_k delta*_{0|k}
yline([-1 1]*om_max*(1 - c_x(1)*d_cl), ':', 'Color', cO)
axis([-1.07*th_max 1.07*th_max -1.12*om_max 1.12*om_max])
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'})
xlabel('\theta [rad]');  ylabel('\omega [rad/s]')
exportgraphics(fig, ['figures/phase_' tag '.pdf'], 'ContentType', 'vector')

% input
t   = (0:Tsim-1)*Ts;
fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 2.5]);  hold on; box on; grid on
stairs(t, Ubarlog, 'Color', cB)                                  % nominal input
stairs(t, Ulog, 'Color', cR)                                     % applied input
yline([-1 1]*u_max, 'r--')                                       % constraint
stairs(t,  u_max*(1 - c_u(1)*D0log), ':', 'Color', cO)          % tightened constraint (delta*_0|k)
stairs(t, -u_max*(1 - c_u(end)*D0log), ':', 'Color', cO)
xlim([0 Tsim*Ts]);  ylim(1.15*u_max*[-1 1])
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8)
xlabel('time [s]');  ylabel('u [Nm]')
exportgraphics(fig, ['figures/input_' tag '.pdf'], 'ContentType', 'vector')

%% ===================== Computation times (for the paper) =====================
% k = 0 is excluded: it includes one-time overhead (first solver call) and has no propagation/rules
idx = 2:Tsim;
t_feedback = t_prop + t_init + t_tail + t_fb + t_input;           % feedback implementation (Algorithm 2)
t_total    = t_solve + t_feedback;                                % per step, without logging/plotting

names = {'Propagation of $\gamma^{\mathrm{p}}_k$', ...
         'Initialization rule~\eqref{eqn:init_rule}', ...
         'Solving Problem~\eqref{eq:homothetic_mpc}', ...
         'Tail $\gamma^{\mathrm{tail}}_k$~\eqref{eqn:tail}', ...
         'Feedback rule~\eqref{eqn:feedback_rule}', ...
         'Input $u_k$~\eqref{eqn:feedback_input}', ...
         'Feedback (all curve operations)', ...
         'Total'};
T_all = [t_prop; t_init; t_solve; t_tail; t_fb; t_input; t_feedback; t_total];

times.names  = names;
times.mean   = 1e3*mean(T_all(:, idx), 2);     % [ms]
times.median = 1e3*median(T_all(:, idx), 2);   % [ms]
times.max    = 1e3*max(T_all(:, idx), [], 2);  % [ms]
times.n_steps = numel(idx);

fprintf('\n===== Computation times tube MPC (k >= 1, %d steps) =====\n', times.n_steps);
for r = 1:numel(names)
    fprintf('%-45s mean %9.3f ms   median %9.3f ms   max %9.3f ms\n', ...
            names{r}, times.mean(r), times.median(r), times.max(r));
end

%% ===================== Save closed-loop results for the comparison table =====================
res.Xlog = Xlog;  res.Ulog = Ulog;
res.delta = delta_max;  res.J_cl = J_cl;
res.delta_lim = d_cl;                                            % largest current tube max_k delta*_{0|k}
res.tight = 100*d_cl*[max(c_x(1:2)), max(c_x(3:4)), max(c_u)];   % omega, theta, u [% of bound], at d_cl
res.t_mpc = t_solve;  res.t_feedback = t_feedback;
res.err_fb = err_fb;  res.err_u = err_u;
res.err_init = err_init;  res.err_ip = err_ip;
save(['plot_data/results_' tag '.mat'], 'res');

