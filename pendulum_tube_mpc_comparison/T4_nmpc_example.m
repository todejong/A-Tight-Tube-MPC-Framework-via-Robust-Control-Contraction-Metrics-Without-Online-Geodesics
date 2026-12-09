close all; clear all; clc;
import casadi.*                          % CasADi must be on the path (parent folder of +casadi)

% T4: nominal NMPC (Section VII-A) with the SAME prediction model f_hat, cost, horizon and initial state as
% T1, T2, but WITHOUT tube and WITHOUT constraint tightening; terminal ingredients from
tag = 'NMPC';

addpath('learned_rccm');                 % polymat_eval (used inside p_fun)
load(fullfile('learned_rccm', 'rccm.mat'));   % f_hat, f_nl, L_x, L_u, Ts, th_max, om_max, u_max
TI = load(fullfile('terminal_ingredients', 'terminal_ingredients_NMPC.mat'));   % NO tightening
P_set = TI.P_set;  P_f = TI.P_f;  K_T = TI.K;

%% MPC setup (CasADi + IPOPT), same settings as T1, T2
N      = 40;      % prediction horizon, N Ts = 1.33 s
Q      = diag([1 10]);
R      = 0.1;
nx     = 2;
nu     = 1;
theta_r = pi;
x_ref   = [0; theta_r];
u_ref   = 0;       % steady-state input of the nominal model (Assumption 3)
kappa_T = @(x) u_ref + K_T*(x - x_ref);             % terminal law of Assumption 8(i)

% ---- check that the terminal set lies in the original constraints (Assumption 8(i), no tightening) ----
Pset_inv = inv(P_set);
marg_x = L_x*x_ref + sqrt(diag(L_x*Pset_inv*L_x'))          - 1;
marg_u = L_u*u_ref + sqrt(diag(L_u*K_T*Pset_inv*K_T'*L_u')) - 1;
fprintf('terminal set check: max state margin %.4f, max input margin %.4f (<= 0 required)\n', max(marg_x), max(marg_u));

%% MPC problem (CasADi): decision vector z = [X(:); U(:)]
X     = SX.sym('X', nx, N+1);
U     = SX.sym('U', nu, N);
xk_p  = SX.sym('xk', nx, 1);           % parameter: measured state x_k

obj  = 0;
g_eq = {};
g_in = {};
for i = 1:N   % build the NMPC problem: Problem 1 without tightening and without (22d)
    obj     = obj + (X(:,i)-x_ref)'*Q*(X(:,i)-x_ref) + (U(:,i)-u_ref)'*R*(U(:,i)-u_ref);   % stage cost
    g_eq{end+1} = X(:,i+1) - f_hat(X(:,i),U(:,i));                 % nominal dynamics (22a)
    g_in{end+1} = L_u*U(:,i) - 1;                                   % input constraints, not tightened
    g_in{end+1} = L_x*X(:,i) - 1;                                   % state constraints, not tightened
end
g_in{end+1} = (X(:,N+1)-x_ref)'*P_set*(X(:,N+1)-x_ref) - 1;        % terminal set (22e)
obj = obj + (X(:,N+1)-x_ref)'*P_f*(X(:,N+1)-x_ref);                % terminal cost
obj = obj / max([eig(P_f); eig(Q); R]);                        % normalize: same minimizer
g_eq{end+1} = X(:,1) - xk_p;                                        % x_bar_{0|k} = x_k (no initialization curve)

g_eq = vertcat(g_eq{:});   n_eq = size(g_eq, 1);
g_in = vertcat(g_in{:});   n_in = size(g_in, 1);

nz    = nx*(N+1) + nu*N;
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

%% Closed-loop simulation on the nonlinear system
Tsim = round(5/Ts);        % 5 s
xk   = [0; -pi];
Xlog    = zeros(nx, Tsim+1);  Xlog(:,1) = xk;
Xbarlog = zeros(nx, Tsim);
Ulog    = zeros(nu, Tsim);
infeas  = false(1, Tsim);       % true: NMPC infeasible, previous prediction applied in open loop
t_solve = nan(1, Tsim);
for k = 1:Tsim
    disp('step = ' + string(k) + '/' + string(Tsim))

    if k == 1
        z_guess = zeros(nz, 1);  z_guess(iX(:)) = repmat(xk, N+1, 1);   % same guess as T1, T2
    else
        Xs = [X_ol(:,2:end), f_hat(X_ol(:,end), kappa_T(X_ol(:,end)))];   % shifted plan + terminal law
        Us = [U_ol(:,2:end), kappa_T(X_ol(:,end))];
        Xs(:,1) = xk;
        z_guess = [Xs(:); Us(:)];
    end
    t0 = tic;
    sol_k = solver('x0', z_guess, 'p', xk, 'lbg', lbg, 'ubg', ubg);
    t_solve(k) = toc(t0);
    st = solver.stats();
    z_opt = full(sol_k.x);
    ok = st.success || viol(z_opt, xk) <= tol_feas;
    if k == 1 && ~ok, error('NMPC at k = 0: %s', st.return_status); end

    if ok
        X_ol = getX(z_opt);  U_ol = getU(z_opt);            % plan applied in open loop if later infeasible
    else
        infeas(k) = true;
        warning('k = %d: NMPC infeasible (%s), previous prediction applied in open loop.', k, st.return_status);
        u_T  = kappa_T(X_ol(:,end));                        % terminal law at the end of the plan
        X_ol = [X_ol(:,2:end), f_hat(X_ol(:,end), u_T)];    % shift the previous prediction
        U_ol = [U_ol(:,2:end), u_T];
    end
    uk = U_ol(:,1);
    Xbarlog(:,k) = X_ol(:,1);  Ulog(:,k) = uk;

    xk          = f_nl(xk, uk);
    Xlog(:,k+1) = xk;
end

%% ===================== Closed-loop quantities =====================
J_cl = 0;
for k = 1:Tsim
    J_cl = J_cl + (Xlog(:,k)-x_ref)'*Q*(Xlog(:,k)-x_ref) + (Ulog(:,k)-u_ref)'*R*(Ulog(:,k)-u_ref);
end

%% ===================== Figures: phase plane and input (same layout as T1, T2) =====================
if ~isfolder(fullfile(pwd, 'figures')), mkdir('figures'); end
cB = [0.30 0.55 0.85];  cR = [0.85 0.33 0.10];  cG = [0.20 0.60 0.30];
circ = [cos(linspace(0,2*pi,100)); sin(linspace(0,2*pi,100))];
ki   = find(infeas);                                % infeasible steps (open loop)

fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 3.2]);  hold on; box on; grid on
e = x_ref + sqrtm(inv(P_set))*circ;  fill(e(2,:), e(1,:), cG, 'FaceAlpha', 0.25, 'EdgeColor', cG)   % terminal set
plot(Xbarlog(2,:), Xbarlog(1,:), 'Color', cB)                    % nominal state (= x_k when feasible)
plot(Xlog(2,:), Xlog(1,:), 'Color', cR)                          % true state
plot(Xlog(2,1), Xlog(1,1), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 4)
plot(Xlog(2,ki), Xlog(1,ki), 'rx', 'MarkerSize', 5, 'LineWidth', 1)   % NMPC infeasible
xline([-1 1]*th_max, 'r--');  yline([-1 1]*om_max, 'r--')        % constraints
axis([-1.07*th_max 1.07*th_max -1.12*om_max 1.12*om_max])
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'})
xlabel('\theta [rad]');  ylabel('\omega [rad/s]')
exportgraphics(fig, ['figures/phase_' tag '.pdf'], 'ContentType', 'vector')

t   = (0:Tsim-1)*Ts;
fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 2.5]);  hold on; box on; grid on
stairs(t, Ulog, 'Color', cR)                                     % applied input (= nominal input)
plot(t(ki), Ulog(ki), 'rx', 'MarkerSize', 5, 'LineWidth', 1)     % NMPC infeasible
yline([-1 1]*u_max, 'r--')                                       % constraint
xlim([0 Tsim*Ts]);  ylim(1.15*u_max*[-1 1])
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8)
xlabel('time [s]');  ylabel('u [Nm]')
exportgraphics(fig, ['figures/input_' tag '.pdf'], 'ContentType', 'vector')

%% ===================== Save results (make_tables.m) =====================
if ~isfolder(fullfile(pwd, 'plot_data')), mkdir('plot_data'); end
res.Xlog = Xlog;  res.Ulog = Ulog;
res.J_cl = J_cl;
res.t_mpc = t_solve;  res.t_feedback = zeros(1, Tsim);
res.infeas = infeas;
save(['plot_data/results_' tag '.mat'], 'res');