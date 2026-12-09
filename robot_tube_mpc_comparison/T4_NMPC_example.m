close all; clear all; clc;
import casadi.*                          % CasADi must be on the path (parent folder of +casadi)

% T4: NOMINAL MPC (Section VII-C) with the SAME bilinear Koopman model (SafEDMD [48]), cost, horizon and initial
tag = 'NMPC_robot';
addpath('learned_rccm');
addpath('shared');                       % functions used by ALL schemes
load(fullfile('learned_rccm', 'rccm.mat'), 'A', 'B0', 'B', 'Ts', 'x_max', 'u_max', 'L_x', 'L_u', 'obs_o', 'obs_r');
TI = load(fullfile('terminal_ingredients', 'terminal_ingredients_NMPC.mat'));   % terminal ingredients (Assumption 8), NO tightening
P_set = TI.P_set;  P_f = TI.P_f;  K_T = TI.K;

%% Model
md     = robot_model(A, B0, B);
f_hat  = md.f;                            % prediction model f: bilinear Koopman model of [32], learned with SafEDMD [48]
f_nl   = @(x,u) f_exact(x, u, Ts);        % true system: exact zero-order-hold flow of (49)

%% MPC setup (CasADi + IPOPT), same settings as T1, T2
N      = 20;
Q      = eye(3);
R      = 1e-3*eye(3);
nx     = 3;
nu     = 3;
x_ref  = zeros(3,1);
u_ref  = zeros(3,1);
x_init = [-1.8; -1.8; pi/2];
Tsim   = 200;

% ---- check that the terminal set lies in the ORIGINAL constraints (Assumption 8(i)) ----
Pset_inv = inv(P_set);
marg_x = L_x*x_ref + sqrt(diag(L_x*Pset_inv*L_x'))         - 1;
marg_u = L_u*u_ref + sqrt(diag(L_u*K_T*Pset_inv*K_T'*L_u')) - 1;
marg_o = obs_r + sqrt(max(eig(Pset_inv(1:2,1:2)))) - vecnorm(obs_o' - x_ref(1:2), 2, 1)';
fprintf('terminal set check: max state margin %.4f, input margin %.4f, obstacle margin %.4f (<= 0 required)\n', ...
        max(marg_x), max(marg_u), max(marg_o));

%% MPC problem (CasADi): decision vector z = [X(:); U(:)]
X     = SX.sym('X', nx, N+1);
U     = SX.sym('U', nu, N);
xk_p  = SX.sym('xk', nx, 1);           % parameter: measured state x_k

obj  = 0;
g_eq = {};
g_in = {};
for i = 1:N
    obj     = obj + (X(:,i)-x_ref)'*Q*(X(:,i)-x_ref) + (U(:,i)-u_ref)'*R*(U(:,i)-u_ref);   % stage cost
    g_eq{end+1} = X(:,i+1) - f_hat(X(:,i),U(:,i));                 % nominal dynamics (22a)
    g_in{end+1} = L_u*U(:,i) - 1;                                   % input constraints (22b), no tightening
    g_in{end+1} = L_x*X(:,i) - 1;                                   % state constraints (22c), box, no tightening
    for j = 1:numel(obs_r)                                          % state constraints (22c), obstacles, no tightening:
        dp = X(1:2,i) - obs_o(j,:)';
        g_in{end+1} = obs_r(j)^2 - dp'*dp;                          % ||p - o_j|| >= r_j, imposed squared (smooth)
    end
end
g_in{end+1} = (X(:,N+1)-x_ref)'*P_set*(X(:,N+1)-x_ref) - 1;        % terminal set (22e)
obj = obj + (X(:,N+1)-x_ref)'*P_f*(X(:,N+1)-x_ref);                % terminal cost
obj = obj / max([eig(P_f); eig(Q); eig(R)]);                   % normalize: same minimizer, better conditioning
g_eq{end+1} = X(:,1) - xk_p;                                        % x_bar_{0|k} = x_k (no tube, replaces (22d))

g_eq = vertcat(g_eq{:});   n_eq = size(g_eq, 1);
g_in = vertcat(g_in{:});   n_in = size(g_in, 1);

iX    = reshape(1:nx*(N+1), nx, N+1);
iU    = nx*(N+1) + reshape(1:nu*N, nu, N);
getX  = @(z) reshape(z(iX(:)), nx, N+1);
getU  = @(z) reshape(z(iU(:)), nu, N);

opts_c = struct;
opts_c.print_time            = false;
opts_c.ipopt.print_level     = 0;
opts_c.ipopt.sb              = 'yes';
opts_c.ipopt.max_iter        = 500;
opts_c.ipopt.tol             = 1e-6;
opts_c.ipopt.constr_viol_tol = 1e-8;
z_sym  = [X(:); U(:)];
solver = nlpsol('solver', 'ipopt', struct('x', z_sym, 'f', obj, 'g', [g_eq; g_in], 'p', xk_p), opts_c);
lbg    = [zeros(n_eq, 1); -inf(n_in, 1)];
ubg    = zeros(n_eq + n_in, 1);
g_fun  = casadi.Function('g_fun', {z_sym, xk_p}, {[g_eq; g_in]});
viol   = @(z, p) max([0; abs(full(g_fun(z, p))) .* [ones(n_eq, 1); zeros(n_in, 1)]; ...
                         full(g_fun(z, p)) .* [zeros(n_eq, 1); ones(n_in, 1)]]);   % max constraint violation
tol_feas = 1e-6;

%% Closed-loop simulation on the true system
xk   = x_init;
Xlog    = zeros(nx, Tsim+1);  Xlog(:,1) = xk;
Xbarlog = zeros(nx, Tsim);
Ulog    = zeros(nu, Tsim);
infeas  = false(1, Tsim);       % true: NMPC infeasible, previous prediction applied in open loop
Xpred   = cell(1, Tsim);
t_solve = nan(1, Tsim);
for k = 1:Tsim                                  % MATLAB k = 1 is paper time k = 0
    disp('step = ' + string(k) + '/' + string(Tsim))

    if k == 1
        % k = 0: same initial guesses as T1, T2, lowest feasible cost kept
        guesses = {[-0.62 -0.80; -0.35 -0.70], []};
        best_f = inf;  t0 = tic;
        for gi = 1:numel(guesses)
            [Zg, Vg] = waypoint_guess(xk, guesses{gi}, N, Ts, f_hat, u_max);
            z_guess = [Zg(:); Vg(:)];
            sol_g = solver('x0', z_guess, 'p', xk, 'lbg', lbg, 'ubg', ubg);
            st = solver.stats();
            fprintf('k = 0, initial guess %d: %s, cost %.4f\n', gi, st.return_status, full(sol_g.f));
            if st.success && full(sol_g.f) < best_f, best_f = full(sol_g.f);  z_opt = full(sol_g.x); end
        end
        t_solve(k) = toc(t0);
        if isinf(best_f), error('NMPC at k = 0: no feasible solution'); end
        ok = true;
    else
        % warm start: shifted previous plan, appended by the terminal law (Assumption 8(i))
        Xs = [X_ol(:,2:end), f_hat(X_ol(:,end), K_T*X_ol(:,end))];
        Us = [U_ol(:,2:end), K_T*X_ol(:,end)];
        Xs(:,1) = xk;
        t0 = tic;
        sol_k = solver('x0', [Xs(:); Us(:)], 'p', xk, 'lbg', lbg, 'ubg', ubg);
        t_solve(k) = toc(t0);
        st = solver.stats();
        z_opt = full(sol_k.x);
        ok = st.success || viol(z_opt, xk) <= tol_feas;
    end

    if ok
        X_opt = getX(z_opt);  U_opt = getU(z_opt);
        X_ol  = X_opt;  U_ol = U_opt;                       % plan applied in open loop if later infeasible
        uk    = U_opt(:,1);  Xbarlog(:,k) = X_opt(:,1);  Xpred{k} = X_opt;
    else
        infeas(k) = true;
        warning('k = %d: NMPC infeasible (%s), previous prediction applied in open loop.', k, st.return_status);
        u_T  = K_T*X_ol(:,end);                                   % terminal law at the end of the plan
        X_ol = [X_ol(:,2:end), f_hat(X_ol(:,end), u_T)];          % shift the previous prediction
        U_ol = [U_ol(:,2:end), u_T];
        uk   = U_ol(:,1);  Xbarlog(:,k) = X_ol(:,1);  Xpred{k} = X_ol;
    end
    Ulog(:,k) = uk;

    xk          = f_nl(xk, uk);
    Xlog(:,k+1) = xk;
end

%% ===================== Closed-loop quantities =====================
J_cl = 0;                                       % closed-loop cost J_cl (Section VII-A)
for k = 1:Tsim
    J_cl = J_cl + (Xlog(:,k)-x_ref)'*Q*(Xlog(:,k)-x_ref) + (Ulog(:,k)-u_ref)'*R*(Ulog(:,k)-u_ref);
end
d_all  = squeeze(min(vecnorm(permute(Xlog(1:2,:), [1 3 2]) - obs_o', 2, 1) - obs_r', [], 2));   % clearance per step [m]
d_obs  = min(d_all);

%% ===================== Save closed-loop results (make_tables.m) and figure =====================
res.Xlog = Xlog;  res.Xbarlog = Xbarlog;
res.J_cl = J_cl;
res.Xpred0 = Xpred{1};  res.Dpred0 = zeros(1, N+1);
res.obs_tight = 0;  res.d_obs = d_obs;
res.t_mpc = t_solve;
res.infeas = infeas;
res.W_pp = eye(2);  res.obs_o = obs_o;  res.obs_r = obs_r;  res.P_set = P_set;  res.x_max = x_max;
if ~isfolder(fullfile(pwd, 'plot_data')), mkdir('plot_data'); end
save(['plot_data/results_' tag '.mat'], 'res');

if ~isfolder(fullfile(pwd, 'figures')), mkdir('figures'); end
fig = plot_robot_xy(res, 'plan');
exportgraphics(fig, ['figures/xy_' tag '.pdf'], 'ContentType', 'vector')
