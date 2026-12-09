close all; clear all; clc;
import casadi.*                          % CasADi must be on the path (parent folder of +casadi)

% T3: the tube MPC of [32] for the omnidirectional robot (Section VII-C), recreated as closely as possible
tag    = 'T3_robot';
addpath('shared');  addpath('hs_method');
addpath(fullfile('..', 'robust_ccm_tube-master', 'utilities'));            % clencurt [25]

load(fullfile('learned_model', 'robot_model.mat'), 'A', 'B0', 'B', 'Ts', 'x_max', 'u_max');
md     = robot_model(A, B0, B);
Phi    = md.Phi;
f_hat  = md.f;
f_true = @(x,u) f_exact(x, u, Ts);       % true system: exact flow of (49) under zero-order hold, [32, (8)]
obs_o = [-0.5 -1.2; -0.7 -0.4; 0.4 -1.1];  obs_r = [0.3; 0.3; 0.2];
nx = 3;  nu = 3;  n_obs = numel(obs_r);

%% Error bound [32, (10)] and settings of [32, Sec. IV-B]
c_x    = 4.2e-4;   c_u = 3.5e-3;         % user-selected constants of [32] (91.4% empirical coverage)
N      = 20;
Q      = eye(3);
R      = 1e-3*eye(3);
lambda = 100;                            % tube-radius weight in the cost [32, (31)]
tau    = Ts;                             % computation-time limit of [32, Alg. 2]
Tsim   = 200;                            % 20 s
x0     = [-1.8; -1.8; pi/2];

%% Metric, feedback gain and constants ([32, App. III])
T = hs_robot_tables();
W_x = @(x) hs_mat(T.Wc, T.EX, x);
K_x = @(x) hs_mat(T.Lc, T.EX, x)/hs_mat(T.Wc, T.EX, x);         % K = L W^{-1}, [32, (48)]
rho_c = T.rho_c;  alpha2 = T.alpha2;
c_xj = T.c_x;  c_uj = T.c_u;  c_ob = T.c_obs;
sq = sqrt(1 - rho_c);  sa2 = sqrt(alpha2);
fprintf('rho_c = %.4f, alpha2 = %.4f, c_x = %.4f, c_u = [%.3f %.3f %.3f], c_obs = %.4f\n', ...
        rho_c, alpha2, max(c_xj), c_uj(1:3), max(c_ob));

%% [32, Problem 1] (CasADi): decision vector w = [Z(:); V(:); Dl(:)]
Z  = SX.sym('Z', nx, N+1);               % nominal states  z_{i|k}
V  = SX.sym('V', nu, N);                 % nominal inputs  v_{i|k}
Dl = SX.sym('D', 1, N+1);                % tube radii      delta_{i|k}
xk_p = SX.sym('xk', nx, 1);              % parameter: measured state x(k)
Mk_p = SX.sym('Mk', nx*nx, 1);           % parameter: metric M(x(k)) for V(x(k), z_0)
nrm  = @(v) sqrt(v'*v + 1e-10);          % smooth Euclidean norm (upper bound, for IPOPT)

obj = 0;  g_eq = {};  g_in = {};
for i = 1:N                                                          % paper i = 0..N-1
    obj = obj + Z(:,i)'*Q*Z(:,i) + V(:,i)'*R*V(:,i) + lambda*Dl(i)^2;                        % stage cost + tube penalty [32, (31)]
    g_eq{end+1} = Z(:,i+1) - f_hat(Z(:,i), V(:,i));                                          % nominal dynamics [32, (30a)]
    g_eq{end+1} = Dl(i+1) - sq*Dl(i) - sa2*(c_x*nrm(Phi(Z(:,i))) + c_u*nrm(V(:,i)));         % tube dynamics [32, (30b)]
    g_in{end+1} = [ Z(:,i) - x_max; -Z(:,i) - x_max] + c_xj*Dl(i);                           % tightened state constraints [32, (30c)]
    g_in{end+1} = [ V(:,i) - u_max; -V(:,i) - u_max] + c_uj*Dl(i);                           % tightened input constraints [32, (30c)]
    for j = 1:n_obs                                                  % obstacles [32, (30c)]: r_j - ||p - o_j|| + c_j delta <= 0,
        dp = Z(1:2,i) - obs_o(j,:)';
        g_in{end+1} = (obs_r(j) + c_ob(j)*Dl(i))^2 - dp'*dp;                                 % imposed squared (smooth)
    end
end
% terminal set [32, Prop. 3]: z_N = 0 and h_j(0, 0) + c_j delta_N <= 0; terminal cost lambda/rho_c delta_N^2
g_eq{end+1} = Z(:,N+1);
g_in{end+1} = [-x_max; -x_max] + c_xj*Dl(N+1);
g_in{end+1} = [-u_max; -u_max] + c_uj*Dl(N+1);
g_in{end+1} = obs_r + c_ob*Dl(N+1) - vecnorm(obs_o, 2, 2);
obj = obj + lambda/rho_c*Dl(N+1)^2;
% [32, (30d)]: V(x(k), z_0) = delta_0, with the straight line in the metric at x(k) (geodesic for constant M);
d_min = 1e-4;
dz = xk_p - Z(:,1);
g_in{end+1} = dz'*reshape(Mk_p, nx, nx)*dz + d_min^2 - Dl(1)^2;

g_eq = vertcat(g_eq{:});  n_eq = size(g_eq,1);
g_in = vertcat(g_in{:});  n_in = size(g_in,1);
w    = [Z(:); V(:); Dl(:)];
nw_  = numel(w);
iZ = reshape(1:nx*(N+1), nx, N+1);  iV = nx*(N+1) + reshape(1:nu*N, nu, N);  iD = nx*(N+1) + nu*N + (1:N+1);
lbw = [-inf(nx*(N+1) + nu*N, 1); zeros(N+1, 1)];  ubw = inf(nw_, 1);
lbg = [zeros(n_eq,1); -inf(n_in,1)];  ubg = zeros(n_eq + n_in, 1);
p_k = [xk_p; Mk_p];

opts_c = struct;
opts_c.print_time            = false;
opts_c.ipopt.print_level     = 0;
opts_c.ipopt.sb              = 'yes';
opts_c.ipopt.max_iter        = 500;
opts_c.ipopt.tol             = 1e-6;
opts_c.ipopt.constr_viol_tol = 1e-8;
opts_0 = opts_c;  opts_0.ipopt.max_iter = 5000;                   % k = 0: offline, no time limit
solver0 = nlpsol('solver0', 'ipopt', struct('x', w, 'f', obj, 'g', [g_eq; g_in], 'p', p_k), opts_0);
opts_c.ipopt.max_cpu_time    = tau;      % [32, Alg. 2]: at most tau per step
solver  = nlpsol('solver',  'ipopt', struct('x', w, 'f', obj, 'g', [g_eq; g_in], 'p', p_k), opts_c);
J_fun   = Function('J', {w}, {obj});
g_fun   = Function('g', {w, p_k}, {[g_eq; g_in]});
feas    = @(wv, pv) all(abs(full(g_eq_part(g_fun(wv, pv), n_eq))) <= 1e-6) && ...
                    all(full(g_in_part(g_fun(wv, pv), n_eq)) <= 1e-6) && all(wv(iD) >= 0);

%% Feedback [32, (32)] with the gain of [32] along the line z -> x (the metric of [32] is constant up to ~1e-6)
[r_q, w_q] = clencurt(20);
kappa = @(xk, z0, v0) feedback_line(z0, v0, xk, K_x, r_q, w_q);
kappa(0.1*ones(3,1), zeros(3,1), zeros(3,1));                     % warm-up (first-call overhead)
len_V = @(xk, z0) sqrt((xk - z0)'*inv(W_x(xk))*(xk - z0) + d_min^2);  % V(x, z) along the line (+ d_min)

%% Closed loop ([32, Alg. 2])
xk = x0;
Xlog = zeros(nx, Tsim+1);  Xlog(:,1) = xk;
Zlog = zeros(nx, Tsim);  Ulog = zeros(nu, Tsim);
W_pp = zeros(2, 2, Tsim);
t_solve = nan(1, Tsim);  t_geo = nan(1, Tsim);  Zpred = cell(1, Tsim);
for k = 1:Tsim
    disp('step = ' + string(k) + '/' + string(Tsim))
    Mk = inv(W_x(xk));  pk = [xk; Mk(:)];

    if k == 1
        % k = 0 (offline, no time limit). Obstacles make the problem nonconvex: same initial guesses as for
        % T1 and T2 (waypoint_guess.m: through the gap between the two large obstacles, straight line).
        % [32, Alg. 2]: a feasible guess is a candidate; the solver may improve it; lowest cost is kept.
        guesses = {[-0.62 -0.80; -0.35 -0.70], []};
        J_best = inf;  t0 = tic;
        for gi = 1:numel(guesses)
            [Zg, Vg, Dg] = initial_guess(xk, guesses{gi}, N, Ts, f_hat, Phi, u_max, sq, sa2, c_x, c_u, d_min);
            w0 = [Zg(:); Vg(:); Dg(:)];
            g0 = full(g_fun(w0, pk));
            sol = solver0('x0', w0, 'p', pk, 'lbx', lbw, 'ubx', ubw, 'lbg', lbg, 'ubg', ubg);
            st = solver0.stats();  w_sol = full(sol.x);
            fprintf('k = 0, initial guess %d: guess infeasibility %.3e, solver %s, cost %.4f\n', ...
                    gi, max(g0(n_eq+1:end)), st.return_status, full(J_fun(w_sol)));
            for cand = {w_sol, w0}
                wc = cand{1};
                if feas(wc, pk) && full(J_fun(wc)) < J_best, J_best = full(J_fun(wc));  w_best = wc; end
            end
        end
        t_solve(k) = toc(t0);
        if isinf(J_best), error('k = 0: no feasible solution from any initial guess'); end
    else
        % candidate [32, Alg. 2]: shifted previous solution, z_N = 0, v_{N-1} = k_f = 0, delta from [32, (30b), (30d)]
        Zc = [w_best_Z(:,2:end), zeros(nx,1)];  Vc = [w_best_V(:,2:end), zeros(nu,1)];
        Dc = zeros(1, N+1);  Dc(1) = len_V(xk, Zc(:,1));
        for i = 1:N, Dc(i+1) = sq*Dc(i) + sa2*(c_x*norm(Phi(Zc(:,i))) + c_u*norm(Vc(:,i))); end
        w_best = [Zc(:); Vc(:); Dc(:)];
        if ~feas(w_best, pk), warning('k = %d: shifted candidate infeasible (error bound violated?)', k); end
        J_best = full(J_fun(w_best));

        t0 = tic;  sol = solver('x0', w_best, 'p', pk, 'lbx', lbw, 'ubx', ubw, 'lbg', lbg, 'ubg', ubg);  t_solve(k) = toc(t0);
        w_sol = full(sol.x);
        st = solver.stats();
        if st.success && feas(w_sol, pk) && full(J_fun(w_sol)) < J_best
            w_best = w_sol;
        end
    end

    % local solution [32, (33)]: z = 0, v = 0, delta_i = sqrt(1 - rho_c)^i V(x(k), 0)
    w_loc = [zeros(nx*(N+1) + nu*N, 1); (sq.^(0:N))'*len_V(xk, zeros(nx,1))];
    if feas(w_loc, pk) && full(J_fun(w_loc)) < full(J_fun(w_best))
        w_best = w_loc;
    end

    w_best_Z = reshape(w_best(iZ(:)), nx, N+1);  w_best_V = reshape(w_best(iV(:)), nu, N);
    z0 = w_best_Z(:,1);  v0 = w_best_V(:,1);
    t0 = tic;  uk = kappa(xk, z0, v0);  t_geo(k) = toc(t0);                % [32, (32)]

    Zlog(:,k) = z0;  Ulog(:,k) = uk;  Zpred{k} = w_best_Z;
    Wk = W_x(z0);  W_pp(:,:,k) = Wk(1:2,1:2);
    if k == 1, Dpred0 = w_best(iD)'; end

    xk = f_true(xk, uk);
    Xlog(:,k+1) = xk;
end

d_obs  = min(vecnorm(permute(Xlog(1:2,:), [1 3 2]) - obs_o', 2, 1) - obs_r', [], 'all');
J_cl = 0;
for k = 1:Tsim, J_cl = J_cl + Xlog(:,k)'*Q*Xlog(:,k) + Ulog(:,k)'*R*Ulog(:,k); end

%% ===================== Save closed-loop results (make_tables.m) and figure =====================
d_plan = max(Dpred0);                                              % largest tube of the first plan
res.Xlog = Xlog;  res.Xbarlog = Zlog;
res.Xpred0 = Zpred{1};  res.Dpred0 = Dpred0;  res.delta = d_plan;  res.J_cl = J_cl;
res.tight = 100*d_plan*[c_xj(1)/x_max(1), c_xj(3)/x_max(3), c_uj(1)/u_max(1), c_uj(3)/u_max(3)];
res.obs_tight = max(c_ob)*d_plan;  res.d_obs = d_obs;
res.t_mpc = t_solve;  res.t_feedback = t_geo;
res.W_pp = W_pp;  res.obs_o = obs_o;  res.obs_r = obs_r;  res.P_set = [];  res.x_max = x_max;
if ~isfolder(fullfile(pwd, 'plot_data')), mkdir('plot_data'); end
if ~isfolder(fullfile(pwd, 'figures')), mkdir('figures'); end
save(['plot_data/results_' tag '.mat'], 'res');
fig = plot_robot_xy(res, 'plan');
exportgraphics(fig, ['figures/xy_' tag '.pdf'], 'ContentType', 'vector')

%% Local functions
function [Z, V, Dl] = initial_guess(x0, WP, N, Ts, f_hat, Phi, u_max, sq, sa2, c_x, c_u, d_min)
% waypoint_guess.m (same guess as for T1, T2), delta from [32, (30b)] with delta_0 = d_min
[Z, V] = waypoint_guess(x0, WP, N, Ts, f_hat, u_max);
Dl = zeros(1, N+1);  Dl(1) = d_min;
for i = 1:N, Dl(i+1) = sq*Dl(i) + sa2*(c_x*norm(Phi(Z(:,i))) + c_u*norm(V(:,i))); end
end

function v = g_eq_part(g, n_eq), v = g(1:n_eq); end
function v = g_in_part(g, n_eq), v = g(n_eq+1:end); end