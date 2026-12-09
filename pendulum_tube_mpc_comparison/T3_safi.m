close all; clear all; clc;
import casadi.*                          % CasADi must be on the path (parent folder of +casadi)

% T3: discrete-time counterpart of the homothetic tube MPC of [26, (18)] (Section VII-A), robust case
% (no parameter adaptation), with the SAME M, K and c_j as T1 and T2.
tag = 'T3_sasfi';

addpath('learned_rccm');                 % polymat_eval (used inside W_fun, Y_fun)
addpath(fullfile('..', 'robust_ccm_tube-master', 'utilities'));            % clencurt, compute_cheby [25]
addpath(fullfile('..', 'robust_ccm_tube-master', 'rccm', 'control_law_online'));   % RiemannEnergy, energyGradient [25], startup check only
addpath('shared');                       % functions used by ALL schemes
addpath('hs_method');                    % geodesic_setup, geodesic_feedback (geodesic feedback of T3)
load(fullfile('learned_rccm', 'rccm.mat'));   % W_fun, Y_fun, K_fun, M_fun, f_hat, f_nl, A_num, G, w_bar, rho_c, ...

% state x = [omega; theta]
% Tube MPC of [26] converted to discrete time (Section VII-A):

%% MPC setup (CasADi + IPOPT), same problem as for our scheme
N      = 40;               % prediction horizon, N Ts = 1.33 s
Q      = diag([1 10]);     % weights on [omega; theta]
R      = 0.1;
nx     = 2;
nu     = 1;

theta_r = pi;
x_ref   = [0; theta_r];
u_ref   = 0;       % steady-state input of the nominal model (Assumption 3)

B_hat = f_hat([0;0], 1) - f_hat([0;0], 0);       % input Jacobian, exact since f_hat is affine in u

%% ===================== Tube coefficients of [26] for the same M, K =====================
h_fd   = 1e-5;
dsqrtM = @(th) (sqrtm(M_fun(th + h_fd)) - sqrtm(M_fun(th - h_fd)))/(2*h_fd);   % dM^{1/2}/dtheta
e2     = [0; 1];
th_grid = linspace(-th_dom, th_dom, 601);
om_grid = linspace(-om_max, om_max, 81);
L_D = 0;
for th = th_grid
    Wx  = W_fun(th);
    Acl = A_num(th) + B_hat*K_fun(th);
    row = sqrt(e2'*Acl*Wx*Acl'*e2);                 % ||e_2' A_cl M^{-1/2}||
    for om = om_grid
        dMG = norm(dsqrtM(th + Ts*om)*G);            % theta+ = theta + Ts*omega (not affected by u, w)
        L_D = max(L_D, w_bar*dMG*row);
    end
end
lam_S = sqrt(1 - rho_c) + L_D;
if lam_S >= 1
    error('lam_S = sqrt(1 - rho_c) + L_D = %.4f >= 1: the Sasfi tube is unbounded for this M, K.', lam_S);
end

% disturbance term ||G w||_{M(z)}, maximized over the vertices of W (n_w = 1: +-w_bar give the same value)
W_v       = w_bar(:)'.*[1; -1];                                          % vertices (n_w = 1)
dist_num  = @(th) max(arrayfun(@(v) sqrt((G*W_v(v,:)')'*M_fun(th)*(G*W_v(v,:)')), 1:size(W_v,1)));
delta_fp  = dist_num(theta_r)/(1 - lam_S);                               % smallest admissible delta_f (fixed point at x_ref)
fprintf('Sasfi: rho_c = %.4f, L_D = %.4g, lam_S = %.4f, fixed point at x_ref %.4g (ours delta_max = %.4g)\n', ...
        rho_c, L_D, lam_S, delta_fp, delta_max);

c_x_row = cx_rows(:)/delta_max;            % c_j (Remark 1), state rows
c_u_row = cu_rows(:)/delta_max;            % c_j (Remark 1), input rows

% ---- terminal set [26, Prop. 11]: {x_bar = x_ref, delta <= delta_f} with the smallest admissible delta_f
delta_f_S = min([(1 - L_x*x_ref)./c_x_row; (1 - L_u*u_ref)./c_u_row]);   % h(x_ref, u_ref) + c delta_f_S = 0 (tightest row)
delta_f   = delta_fp;                    % lam_S delta_f + max_v ||G w_v||_{M(x_ref)} = delta_f: invariant at x_ref
if delta_fp > delta_f_S
    error('Terminal set empty: f_delta(delta_f, x_ref) <= 0 needs delta_f >= %.4g > %.4g.', delta_fp, delta_f_S);
end

%% Curves, quadrature grids and metric: shared/setup_curves.m, the SAME for all schemes
N_w = 20;                                               % N_w + 1 quadrature nodes per curve (Appendix B)
[CV, W_fcn, dW_dxi_fcn] = setup_curves(N_w, W_fun, Y_fun, K_fun, A_num, f_hat, p_fun, dp_fun, th_dom);   % quadrature nodes and weights (App. B), Chebyshev basis (51), metric
N_gamma = CV.N_gamma;   Tm = CV.Tm;   Tdm = CV.Tdm;     % curve degree; basis and its derivative at the nodes

%% Geodesic problem: pseudospectral method of [28] with the code of [25] (Section VII-A)
geo = geodesic_setup(CV, W_fcn, dW_dxi_fcn);

%% Warm-up of the online curve operations (first-call compilation not timed; same in all scripts)
for r = 1:5
    [u_t, ~, cg_t] = geodesic_feedback([0.5; -1], 0, [1.2; 0.4], geo, CV);
    Gu_t = input_curve(cg_t, 0, u_t, CV);
    curve_propagate(cg_t*Tm, cg_t*Tdm, Gu_t, [0.01; 0], CV);
end

%% MPC problem (CasADi): decision vector z = [X(:); U(:); D(:); Cc(:)], D = tube sizes, Cc = curve gamma_k
X     = SX.sym('X', nx, N+1);          % nominal states  x_bar_{i|k}
U     = SX.sym('U', nu, N);            % nominal inputs  u_bar_{i|k}
D     = SX.sym('D', 1, N+1);           % tube radii      delta_{i|k}, i = 0..N
Cc    = SX.sym('Cc', nx, N_gamma+1);   % curve gamma_k(s) = Cc T(s) from x_bar_{0|k} to x_k
xk_p  = SX.sym('xk', nx, 1);           % parameter: measured state x_k

% symbolic disturbance term ||G w_v||_{M(theta)}, M = W^{-1} with the 2x2 inverse (no inv() on SX)
dist_sym = @(th) dist_casadi(W_fun(th), G, W_v);

obj  = 0;
g_eq = {};
g_in = {};
for i = 1:N   % build the MPC problem ([26, (18)])
    obj     = obj + (X(:,i)-x_ref)'*Q*(X(:,i)-x_ref) + (U(:,i)-u_ref)'*R*(U(:,i)-u_ref);   % stage cost
    g_eq{end+1} = X(:,i+1) - f_hat(X(:,i),U(:,i));                 % nominal dynamics
    g_in{end+1} = L_u*U(:,i) - 1 + c_u_row*D(i);                    % tightened input constraints, c_j delta_{i|k}
    g_in{end+1} = L_x*X(:,i) - 1 + c_x_row*D(i);                    % tightened state constraints, c_j delta_{i|k}
end
for i = 1:N
    g_eq{end+1} = D(i+1) - lam_S*D(i) - dist_sym(X(2,i+1));         % tube dynamics [26, (13d)], discrete time
end
g_eq{end+1} = X(:,N+1) - x_ref;                                     % terminal equality x_bar_N = x_ref [26, Prop. 11]

% initial condition [26, (18e)] L(gamma_k) <= delta_0, as E(gamma_k) <= delta_0^2, gamma_k(0) = x_bar_{0|k}, gamma_k(1) = x_k
g_eq{end+1} = Cc*Tm(:,1)   - X(:,1);
g_eq{end+1} = Cc*Tm(:,end) - xk_p;
E_cas = curve_energy(Cc, CV.Tg, CV.Tdg, CV.w_g, CV);      % same energy function, on the geodesic grid (2 N_gamma + 1 nodes)
g_in{end+1} = E_cas - D(1)^2;

obj = obj / max([eig(Q); R]);          % scaling only (same minimizer)

g_eq = vertcat(g_eq{:});   n_eq = size(g_eq, 1);
g_in = vertcat(g_in{:});   n_in = size(g_in, 1);

nz    = nx*(N+1) + nu*N + (N+1) + nx*(N_gamma+1);
iX    = reshape(1:nx*(N+1), nx, N+1);
iU    = nx*(N+1) + reshape(1:nu*N, nu, N);
iD    = nx*(N+1) + nu*N + (1:N+1);
iC    = nx*(N+1) + nu*N + (N+1) + (1:nx*(N_gamma+1));
getX  = @(z) reshape(z(iX(:)), nx, N+1);
getU  = @(z) reshape(z(iU(:)), nu, N);
getD  = @(z) reshape(z(iD(:)), 1, N+1);

opts_c = struct;
opts_c.print_time            = false;
opts_c.ipopt.print_level     = 0;
opts_c.ipopt.sb              = 'yes';
opts_c.ipopt.max_iter        = 3000;
opts_c.ipopt.tol             = 1e-6;
opts_c.ipopt.constr_viol_tol = 1e-8;

delta_min = 1e-4*delta_fp;
lbz = -inf(nz, 1);  lbz(iD) = 0;  lbz(iD(1)) = delta_min;
ubz =  inf(nz, 1);  ubz(iD(end)) = delta_f;                       % delta_N <= delta_f as a bound

z_sym   = [X(:); U(:); D(:); Cc(:)];
g_all   = [g_eq; g_in];
solver  = nlpsol('solver_sasfi', 'ipopt', struct('x', z_sym, 'f', obj, 'g', g_all, 'p', xk_p), opts_c);
lbg     = [zeros(n_eq, 1); -inf(n_in, 1)];
ubg     = zeros(n_eq + n_in, 1);
g_fun   = casadi.Function('g_fun', {z_sym, xk_p}, {g_all});
viol    = @(z, p) max([0; full(g_fun(z, p)) - ubg; lbg - full(g_fun(z, p)); lbz - z; z - ubz]);
tol_feas = 1e-6;

C_line = @(a, b) curve_line(a, b, CV);                             % straight line a -> b
E_hat  = @(C) curve_energy(C, CV.Tg, CV.Tdg, CV.w_g, CV);          % energy on the geodesic grid
tube_seq = @(d0, Xs) tube_recursion(d0, Xs, lam_S, dist_num);      % delta_{0..N} along nominal states Xs

%% Closed-loop simulation on the nonlinear system
Tsim = round(5/Ts);        % 5 s
xk   = [0; -pi];
Xlog    = zeros(nx, Tsim+1);  Xlog(:,1) = xk;
Xbarlog = zeros(nx, Tsim);
Ulog    = zeros(nu, Tsim);
Ubarlog = zeros(nu, Tsim);
t_geo   = nan(1, Tsim);
t_prep  = nan(1, Tsim);
D0log   = zeros(1, Tsim);
t_prop  = nan(1, Tsim);
t_solve = nan(1, Tsim);
for k = 1:Tsim                                  % MATLAB k = 1 is paper time k = 0
    disp('step = ' + string(k) + '/' + string(Tsim))

    z_guess = zeros(nz, 1);
    if k == 1
        Xg = repmat(xk, 1, N+1);
        z_guess(iX(:)) = Xg(:);
        z_guess(iD)    = tube_seq(delta_min, Xg);
        z_guess(iC)    = reshape(C_line(xk, xk), [], 1);
    else
        % propagate the previous geodesic through the model: candidate curve x_bar*_{1|k-1} -> x_k
        t0 = tic;
        w_prev = xk - f_hat(x_prev, u_prev);                           % = G w_{k-1}, from the measurement (42)
        C_ip   = curve_propagate(G_prev, dG_prev, Gu_prev, w_prev, CV);
        t_prop(k) = toc(t0);
        E_p        = E_hat(C_ip);

        % recursive-feasibility candidate: shifted plan with u_ref appended, delta_{0|k} = sqrt(E(c+))
        u_app = u_ref;
        Xg = [X_opt(:,2:end), f_hat(X_opt(:,end), u_app)];
        z_guess(iX(:)) = Xg(:);
        z_guess(iU(:)) = reshape([U_opt(:,2:end), u_app], [], 1);
        z_guess(iD)    = tube_seq(max(sqrt(E_p), delta_min), Xg);
        z_guess(iC)    = C_ip(:);
    end

    %% Solve the MPC problem
    t0 = tic;
    sol_k = solver('x0', z_guess, 'p', xk, 'lbx', lbz, 'ubx', ubz, 'lbg', lbg, 'ubg', ubg);
    t_solve(k) = toc(t0);
    st = solver.stats();
    z_opt = full(sol_k.x);
    if ~st.success
        v_sol = viol(z_opt, xk);
        if v_sol <= tol_feas
            warning('k = %d: %s, feasible iterate used (violation %.1e).', k, st.return_status, v_sol);
        elseif k > 1 && viol(z_guess, xk) <= tol_feas
            z_opt = z_guess;
            warning('k = %d: %s, shifted candidate used (iterate violation %.1e).', k, st.return_status, v_sol);
        else
            error('MPC problem at k = %d: %s (violation %.1e, no feasible fallback)', k, st.return_status, v_sol);
        end
    end
    X_opt     = getX(z_opt);
    U_opt     = getU(z_opt);
    D_opt     = getD(z_opt);
    ubar      = U_opt(:,1);
    xbar      = X_opt(:,1);

    %% feedback along the minimizing geodesic x_bar*_{0|k} -> x_k ([26, (10)]), computed with [25], [28]
    t0 = tic;
    [uk, ~, cg] = geodesic_feedback(xbar, ubar, xk, geo, CV);
    t_geo(k) = toc(t0);

    %% geodesic and its input curve at our nodes (warm start of the next step only)
    t0 = tic;
    G_prev  = cg*Tm;   dG_prev = cg*Tdm;
    Gu_prev = input_curve(cg, ubar, uk, CV);
    t_prep(k) = toc(t0);

    Xbarlog(:,k) = xbar;
    Ubarlog(:,k) = ubar;
    Ulog(:,k)    = uk;
    D0log(k)     = D_opt(1);

    x_prev  = xk;
    u_prev  = uk;

    xk          = f_nl(xk, uk);
    Xlog(:,k+1) = xk;
end

J_cl = 0;
for k = 1:Tsim
    J_cl = J_cl + (Xlog(:,k)-x_ref)'*Q*(Xlog(:,k)-x_ref) + (Ulog(:,k)-u_ref)'*R*(Ulog(:,k)-u_ref);
end

%% ===================== Figures: phase plane and input =====================
cB = [0.30 0.55 0.85];  cR = [0.85 0.33 0.10];  cO = [0.95 0.55 0.10];  cG = [0.20 0.60 0.30];
circ  = [cos(linspace(0,2*pi,100)); sin(linspace(0,2*pi,100))];
kTube = 1:round(0.2/Ts):Tsim;                                   % one tube every 0.2 s
d_tight = max(D0log);                                           % largest current tube delta*_{0|k} along the closed loop (as in Table III)

fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 3.2]);  hold on; box on; grid on
tubeEll = cell(1, numel(kTube));
for i = 1:numel(kTube)
    k = kTube(i);
    tubeEll{i} = Xbarlog(:,k) + D0log(k)*sqrtm(W_fun(Xbarlog(2,k)))*circ;   % metric frozen (visualization)
    fill(tubeEll{i}(2,:), tubeEll{i}(1,:), cB, 'FaceAlpha', 0.15, 'EdgeColor', cB)
end
plot(Xbarlog(2,:), Xbarlog(1,:), 'Color', cB)
plot(Xlog(2,:), Xlog(1,:), 'Color', cR)
plot(Xlog(2,1), Xlog(1,1), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 4)
plot(x_ref(2), x_ref(1), 'o', 'Color', cG, 'LineWidth', 1.5)
xline([-1 1]*th_max, 'r--');  yline([-1 1]*om_max, 'r--')
xline([-1 1]*th_max*(1 - c_x_row(3)*d_tight), ':', 'Color', cO)
yline([-1 1]*om_max*(1 - c_x_row(1)*d_tight), ':', 'Color', cO)
axis([-1.07*th_max 1.07*th_max -1.12*om_max 1.12*om_max])
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'})
xlabel('\theta [rad]');  ylabel('\omega [rad/s]')
exportgraphics(fig, ['figures/phase_' tag '.pdf'], 'ContentType', 'vector')

t   = (0:Tsim-1)*Ts;
fig = figure('Units', 'centimeters', 'Position', [2 2 4.25 2.5]);  hold on; box on; grid on
stairs(t, Ubarlog, 'Color', cB)
stairs(t, Ulog, 'Color', cR)
yline([-1 1]*u_max, 'r--')
stairs(t,  u_max*(1 - c_u_row(1)*D0log), ':', 'Color', cO)
stairs(t, -u_max*(1 - c_u_row(end)*D0log), ':', 'Color', cO)
xlim([0 Tsim*Ts]);  ylim(1.15*u_max*[-1 1])
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8)
xlabel('time [s]');  ylabel('u [Nm]')
exportgraphics(fig, ['figures/input_' tag '.pdf'], 'ContentType', 'vector')

%% ===================== Computation times =====================
idx = 2:Tsim;
names = {'Warm start (propagation + geodesic at the nodes)', ...
         'Solving the MPC problem with the curve', ...
         'Feedback: geodesic + input', ...
         'Total'};
t_mpc   = t_prop + t_solve + [0, t_prep(1:end-1)];
t_mpc(1) = t_solve(1);
t_total = t_mpc + t_geo;
T_all = [t_mpc - t_solve; t_solve; t_geo; t_total];
times.names   = names;
times.mean    = 1e3*mean(T_all(:, idx), 2);
times.median  = 1e3*median(T_all(:, idx), 2);
times.max     = 1e3*max(T_all(:, idx), [], 2);
times.n_steps = numel(idx);
fprintf('\n===== Computation times Sasfi tube MPC (k >= 1, %d steps) =====\n', times.n_steps);
for r = 1:numel(names)
    fprintf('%-50s mean %9.3f ms   median %9.3f ms   max %9.3f ms\n', ...
            names{r}, times.mean(r), times.median(r), times.max(r));
end

%% ===================== Save closed-loop results for make_tables.m =====================
res.Xlog    = Xlog;     res.Ulog    = Ulog;
res.delta_lim = d_tight;                 % largest current tube max_k delta*_{0|k}
res.delta = delta_fp;   res.J_cl = J_cl;   % delta: tube fixed point at x_ref
res.tight = 100*d_tight*[max(c_x_row(1:2)), max(c_x_row(3:4)), max(c_u_row)];   % omega, theta, u [% of bound]
res.t_mpc = t_mpc;
res.t_feedback = t_geo;
save(['plot_data/results_' tag '.mat'], 'res');

%% ===================== Local functions =====================
function d = tube_recursion(d0, Xs, lam_S, dist_num)
% delta_0 = d0, delta_{i+1} = lam_S delta_i + max_v ||G w_v||_{M(x_bar_{i+1})} along the nominal states Xs
    d = zeros(1, size(Xs, 2));  d(1) = d0;
    for i = 1:size(Xs, 2)-1
        d(i+1) = lam_S*d(i) + dist_num(Xs(2,i+1));
    end
end

function v = dist_casadi(Wt, G, W_v)
% max_v ||G w_v||_{M}, M = W^{-1} (2x2 inverse written out, works for CasADi SX)
    detW = Wt(1,1)*Wt(2,2) - Wt(1,2)*Wt(2,1);
    Mt   = [Wt(2,2), -Wt(1,2); -Wt(2,1), Wt(1,1)]/detW;
    v = [];
    for r = 1:size(W_v, 1)
        gw = G*W_v(r,:)';
        q  = sqrt(gw'*Mt*gw);
        if isempty(v), v = q; else, v = fmax(v, q); end   % max over vertices (equal for +-w_bar)
    end
end