close all; clear all; clc;
import casadi.*                          % CasADi must be on the path (parent folder of +casadi)

% T1: proposed RCCM tube MPC with a rigid tube delta_max (Problem 1), geodesic-free (Algorithm 2),
% omni-directional robot with obstacles (Sec. VII-C).
tag = 'T1_robot';
addpath('learned_rccm');                 % trig_poly_eval (used inside Y_fun, K_fun)
addpath('shared');                       % functions used by ALL schemes
addpath(fullfile('..', 'robust_ccm_tube-master', 'utilities'));            % Zhao et al.: clencurt
load(fullfile('learned_rccm', 'rccm.mat'));   % K_fun, W_c, A, B0, B, delta_max, cx_rows, cu_rows, c_obs, m_bar, ...
TI = load(fullfile('terminal_ingredients', 'terminal_ingredients.mat'));   % terminal set for tightening c_j*delta_max
P_set = TI.P_set;  P_f = TI.P_f;  K_T = TI.K;

%% Model
md     = robot_model(A, B0, B);          
f_hat  = md.f;                            % prediction model f: bilinear Koopman model of [32], learned with SafEDMD [48]
f_nl   = @(x,u) f_exact(x, u, Ts);        % true system: exact zero-order-hold flow of (49)
[r_q, w_q] = clencurt(20);                % quadrature nodes for the input integral (56)

%% MPC setup (CasADi + IPOPT),
N      = 20;                    % 2 s prediction horizon
Q      = eye(3);
R      = 1e-3*eye(3);
nx     = 3;
nu     = 3;
x_ref  = zeros(3,1);
u_ref  = zeros(3,1);
x_init = [-1.8; -1.8; pi/2];
Tsim   = 200;                   % 20 s
r_tight = obs_r + c_obs*delta_max;       % tightened obstacle radii

% ---- check that the terminal set lies in the TIGHTENED constraints (incl. obstacles) ----
Pset_inv = inv(P_set);
marg_x = L_x*x_ref + sqrt(diag(L_x*Pset_inv*L_x'))          + cx_rows - 1;   % <= 0 required
marg_u = L_u*u_ref + sqrt(diag(L_u*K_T*Pset_inv*K_T'*L_u'))  + cu_rows - 1;   % <= 0 required
marg_o = r_tight + sqrt(max(eig(Pset_inv(1:2,1:2)))) - vecnorm(obs_o' - x_ref(1:2), 2, 1)';
fprintf('terminal set check: max state margin %.4f, input margin %.4f, obstacle margin %.4f (<= 0 required)\n', ...
        max(marg_x), max(marg_u), max(marg_o));
if any([marg_x; marg_u; marg_o] > 0), warning('X_T is not in the tightened constraints: rerun terminal_set_computation.m'); end

%% MPC problem (CasADi): decision vector z = [X(:); U(:); s], s = eta_k  (s only for k >= 1)
X     = SX.sym('X', nx, N+1);          % nominal states  x_bar_{i|k}
U     = SX.sym('U', nu, N);            % nominal inputs  u_bar_{i|k}
s_var = SX.sym('s', 1, 1);             % eta_k in (22d): x_bar_{0|k} = gamma_k^init(eta_k), eta_k in [0,1]
xp_p  = SX.sym('xp', nx, 1);           % parameter: x_bar*_{1|k-1} = gamma_k^init(0)
xk_p  = SX.sym('xk', nx, 1);           % parameter: measured state x_k = gamma_k^init(1) (x_0 at k = 0)

obj  = 0;
g_eq = {};                              % equality constraints  (= 0)
g_in = {};                              % inequality constraints (<= 0)

for i = 1:N   % build the MPC problem (Problem 1)
    obj     = obj + (X(:,i)-x_ref)'*Q*(X(:,i)-x_ref) + (U(:,i)-u_ref)'*R*(U(:,i)-u_ref);   % stage cost
    g_eq{end+1} = X(:,i+1) - f_hat(X(:,i),U(:,i));                 % nominal dynamics (22a)
    g_in{end+1} = L_u*U(:,i) - 1 + cu_rows;                         % tightened input constraints (22b)
    g_in{end+1} = L_x*X(:,i) - 1 + cx_rows;                         % tightened state constraints (22c), box
    for j = 1:numel(obs_r)                                          % tightened state constraints (22c), obstacles:
        dp = X(1:2,i) - obs_o(j,:)';                                % h_j + c^x_j delta_max <= 0, i.e. ||p - o_j|| >= r_tight(j),
        g_in{end+1} = r_tight(j)^2 - dp'*dp;                        % imposed squared (smooth)
    end
end

g_in{end+1} = (X(:,N+1)-x_ref)'*P_set*(X(:,N+1)-x_ref) - 1;        % terminal set (22e)
obj = obj + (X(:,N+1)-x_ref)'*P_f*(X(:,N+1)-x_ref);                % terminal cost
obj = obj / max([eig(P_f); eig(Q); eig(R)]);                   % normalize: same minimizer, better conditioning
g_eq = vertcat(g_eq{:});   n_eq = size(g_eq, 1);
g_in = vertcat(g_in{:});   n_in = size(g_in, 1);

nz_xu = nx*(N+1) + nu*N;                       % number of state/input decision variables
iX    = reshape(1:nx*(N+1), nx, N+1);          % indices of X in z
iU    = nx*(N+1) + reshape(1:nu*N, nu, N);     % indices of U in z
getX  = @(z) reshape(z(iX(:)), nx, N+1);       % X from the solution vector, always nx x (N+1)
getU  = @(z) reshape(z(iU(:)), nu, N);         % U from the solution vector, always nu x N
opts_c = struct;
opts_c.print_time            = false;
opts_c.ipopt.print_level     = 0;              % no IPOPT output
opts_c.ipopt.sb              = 'yes';          % no IPOPT banner
opts_c.ipopt.max_iter        = 500;
opts_c.ipopt.tol             = 1e-6;
opts_c.ipopt.constr_viol_tol = 1e-8;

% k >= 1: (22d) x_bar_{0|k} = gamma_k^init(eta_k), eta_k in [0,1]. W is constant, so the straight line (40)
% from x_bar*_{1|k-1} to x_k is a geodesic and serves as initialization curve (Section VII-C)
g_init  = X(:,1) - (xp_p + s_var*(xk_p - xp_p));
solver  = nlpsol('solver_k', 'ipopt', struct('x', [X(:); U(:); s_var], 'f', obj, 'g', [g_eq; g_init; g_in], 'p', [xp_p; xk_p]), opts_c);
lbg_k   = [zeros(n_eq + nx, 1); -inf(n_in, 1)];
ubg_k   = zeros(n_eq + nx + n_in, 1);
lbz_k   = [-inf(nz_xu, 1); 0];
ubz_k   = [ inf(nz_xu, 1); 1];

% k = 0: (22d) replaced by ||x_bar_{0|0} - x_0||^2 <= delta_max^2 / m_bar (Remark 2)
g_0     = (X(:,1)-xk_p)'*(X(:,1)-xk_p) - delta_max^2/m_bar;
solver0 = nlpsol('solver_0', 'ipopt', struct('x', [X(:); U(:)], 'f', obj, 'g', [g_eq; g_in; g_0], 'p', xk_p), opts_c);
lbg_0   = [zeros(n_eq, 1); -inf(n_in + 1, 1)];
ubg_0   = zeros(n_eq + n_in + 1, 1);
feedback_line(zeros(3,1), zeros(3,1), 0.1*ones(3,1), K_fun, r_q, w_q);   % warm-up of the input (26b) along the line (first-call overhead not timed)
%% Closed-loop simulation on the true system
xk   = x_init;
Xlog    = zeros(nx, Tsim+1);  Xlog(:,1) = xk;   % true state
Xbarlog = zeros(nx, Tsim);                      % nominal initial state x_bar*_{0|k}
Ulog    = zeros(nu, Tsim);                      % applied input
Xpred   = cell(1, Tsim);
t_solve = nan(1, Tsim);  t_fb = nan(1, Tsim);

for k = 1:Tsim                                  % MATLAB k = 1 is paper time k = 0
    disp('step = ' + string(k) + '/' + string(Tsim))
    if k == 1
        %% k = 0 (Algorithm 2, lines 2-3): Problem 1 with the initialization of Remark 2.
        % Nonconvex (obstacles): same initial guesses for all schemes (shared/waypoint_guess.m),
        % through the gap between the two large obstacles and the straight line; lowest feasible cost is kept
        guesses = {[-0.62 -0.80; -0.35 -0.70], []};
        best_f = inf;  t0 = tic;
        for gi = 1:numel(guesses)
            [Zg, Vg] = waypoint_guess(xk, guesses{gi}, N, Ts, f_hat, u_max);
            z_guess = zeros(nz_xu, 1);  z_guess(iX(:)) = Zg(:);  z_guess(iU(:)) = Vg(:);
            sol_g = solver0('x0', z_guess, 'p', xk, 'lbg', lbg_0, 'ubg', ubg_0);
            st = solver0.stats();
            fprintf('k = 0, initial guess %d: %s, cost %.4f\n', gi, st.return_status, full(sol_g.f));
            if st.success && full(sol_g.f) < best_f, best_f = full(sol_g.f);  z_opt = full(sol_g.x); end
        end
        t_solve(k) = toc(t0);
        if isinf(best_f), error('MPC problem at k = 0: no feasible solution'); end
    else
        %% k >= 1 (Algorithm 2, lines 5-7): W constant, so the straight line x_bar*_{1|k-1} -> x_k is a geodesic
        % and is used as gamma_k^init (Section VII-C); no propagation or energy comparison (43) needed.
        % Solve Problem 1, warm start: shifted solution with the last entries repeated, eta_k = 0
        z_guess = zeros(nz_xu + 1, 1);
        z_guess(iX(:)) = reshape([X_opt(:,2:end), X_opt(:,end)], [], 1);
        z_guess(iU(:)) = reshape([U_opt(:,2:end), U_opt(:,end)], [], 1);
        t0 = tic;
        sol_k = solver('x0', z_guess, 'p', [X_opt(:,2); xk], 'lbx', lbz_k, 'ubx', ubz_k, 'lbg', lbg_k, 'ubg', ubg_k);
        t_solve(k) = toc(t0);
        st = solver.stats();
        if ~st.success, error('MPC problem at k = %d: %s', k, st.return_status); end
        z_opt = full(sol_k.x);
    end
    X_opt = getX(z_opt);  U_opt = getU(z_opt);
    xbar  = X_opt(:,1);   ubar  = U_opt(:,1);    % x_bar*_{0|k}, u_bar*_{0|k}
    %% Feedback (Algorithm 2, lines 8-11): the tail (25) of the line is the line x_bar*_{0|k} -> x_k,
    % so gamma_k = tail (44) (gamma_0 by Remark 2); input u_k = gamma_k^u(1) by (26b), (26c)
    t0 = tic;
    uk = feedback_line(xbar, ubar, xk, K_fun, r_q, w_q);
    t_fb(k) = toc(t0);
    Xbarlog(:,k) = xbar;   Ulog(:,k) = uk;   Xpred{k} = X_opt;
    xk          = f_nl(xk, uk);                  % true system (1), here (49) sampled
    Xlog(:,k+1) = xk;
end

%% ===================== Closed-loop quantities =====================
J_cl = 0;
for k = 1:Tsim
    J_cl = J_cl + (Xlog(:,k)-x_ref)'*Q*(Xlog(:,k)-x_ref) + (Ulog(:,k)-u_ref)'*R*(Ulog(:,k)-u_ref);
end
d_obs  = min(vecnorm(permute(Xlog(1:2,:), [1 3 2]) - obs_o', 2, 1) - obs_r', [], 'all');   % clearance [m]

%% ===================== Save closed-loop results (make_tables.m) and figure =====================
res.Xlog = Xlog;  res.Xbarlog = Xbarlog;
res.delta = delta_max;  res.J_cl = J_cl;
res.Xpred0 = Xpred{1};  res.Dpred0 = delta_max*ones(1, N+1);
res.tight = 100*[max(cx_rows([1 2 4 5])), max(cx_rows([3 6])), max(cu_rows([1 2 4 5])), max(cu_rows([3 6]))];  % x/y, theta, u1/u2, u3 [%]
res.obs_tight = c_obs*delta_max;  res.d_obs = d_obs;
res.t_mpc = t_solve;  res.t_feedback = t_fb;
res.W_pp = W_c(1:2,1:2);  res.obs_o = obs_o;  res.obs_r = obs_r;  res.P_set = P_set;  res.x_max = x_max;
if ~isfolder(fullfile(pwd, 'plot_data')), mkdir('plot_data'); end
save(['plot_data/results_' tag '.mat'], 'res');

if ~isfolder(fullfile(pwd, 'figures')), mkdir('figures'); end
fig = plot_robot_xy(res, 'plan');
exportgraphics(fig, ['figures/xy_' tag '.pdf'], 'ContentType', 'vector')
