close all; clear all; clc;
% RCCM synthesis (Problem 3) for the pendulum: state-dependent W(theta), Y(theta) via SOS, constant disturbance
% gain D, x+ = f_hat(x,u) + G w with w in W = {|w| <= w_bar}. Saves the results to ./learned_rccm/rccm.mat.

%% Parameters
g = 9.81;  M = 1;  b = 0.1;  L = 1;  J = M*L^2/3;  Ts = 1/30;
th_max = 3*pi/2;  th_dom = th_max;       % |theta| <= th_max (also the SOS region)
om_max = 10;                             % |omega| <= om_max
u_max  = 10;                             % |u| <= u_max
dW = 4;  dY = 6;                         % polynomial degrees of W(theta), Y(theta)
lambda_list = [0.25 0.5 1 1.5 2 3 5 8 12]; % contraction rates tried, alpha = 1 - exp(-2*lambda*Ts) (same grid as HS)
save_dir = 'learned_rccm';

%% Polynomial approximation of sin: p(pi) = 0, p'(pi) = -1
pw   = [1 3 5];
xg   = linspace(-th_max, th_max, 4001)';
Vp   = xg.^pw;
Cp   = [pi.^pw; pw.*pi.^(pw-1)];
solp = [2*(Vp'*Vp), Cp'; Cp, zeros(2)] \ [2*Vp'*sin(xg); 0; -1];
cp   = solp(1:3);
p_fun  = @(t) (t(:).^pw) * cp;
dp_fun = @(t) (pw .* t(:).^(pw-1)) * cp;

%% Model, state x = [omega; theta]
a_ = 1 - b*Ts/J;   c_ = M*L*g*Ts/(2*J);   d_ = Ts/J;
nx = 2;  nu = 1;
B     = [d_; 0];
f_hat = @(x,u) [a_*x(1) - c_*p_fun(x(2)) + d_*u;  x(2) + Ts*x(1)];   % prediction model
f_nl  = @(x,u) [a_*x(1) - c_*sin(x(2))   + d_*u;  x(2) + Ts*x(1)];   % true system
A_num = @(th) [a_, -c_*dp_fun(th); Ts, 1];                            % Jacobian of f_hat

G     = [1; 0];                                                       % disturbance enters omega only
nw    = size(G, 2);
w_bar = c_*max(abs(sin(xg) - p_fun(xg)));                             % |w| <= w_bar (n_w = 1)
fprintf('p = %.4g th %+.4g th^3 %+.4g th^5,  w_bar = %.4g\n', cp, w_bar);

% vertices of W (disturbance set)
P_sg  = dec2bin(0:2^nw-1, nw) - '0';
P_sg  = 1 - 2*P_sg(P_sg(:,1) == 0, :);
W_v   = (P_sg .* w_bar(:)')';                                         % columns: vertices w_v
W_hat = W_v / norm(w_bar);                                            % normalized vertices w_hat_v

%% Constraints L_x x - 1 <= 0, L_u u - 1 <= 0
L_x = [1/om_max 0; -1/om_max 0; 0 1/th_max; 0 -1/th_max];
L_u = [1/u_max; -1/u_max];

%% SOS setup: theta = th_dom*s, omega = om_max*r, s, r in [-1, 1]
eps_F  = 1e-6;  eps_W = 1e-6;

s = sdpvar(1);  r = sdpvar(1);           % scaled states: s = theta/th_dom, r = omega/om_max, both in [-1, 1]
g_s = 1 - s^2;  g_r = 1 - r^2;           % >= 0 exactly on the box |s| <= 1, |r| <= 1 (S-procedure multipliers)
s_plus = s + Ts*om_max/th_dom*r;         % theta+ = theta + Ts*omega
dp_s = 0;
for i = 1:3, dp_s = dp_s + pw(i)*cp(i)*th_dom^(pw(i)-1)*s^(pw(i)-1); end   % derivative of the polynomial function
A_s  = [a_, -c_*dp_s; Ts, 1];            % Jacobian w.r.t. x
degm = @(dg) max(2*ceil(dg/2) - 2, 0);   % degree of multiplier S, so that deg(S*g_s) <= dg (g_s, g_r have degree 2)
degF = max([dW + 4, dY, dW]);            % degree of F: A*W (deg A = 4), B*Y, W

th_grid = linspace(-th_dom, th_dom, 601);
s_chk = linspace(-1, 1, 61);  r_chk = linspace(-1, 1, 21);
best  = struct('t', inf);

%% Line search over the contraction rate
for lambda = lambda_list
    alpha = 1 - exp(-2*lambda*Ts); % contraction rate 

    Wc = cell(dW+1,1);  Yc = cell(dY+1,1);
    Ws = zeros(nx);  Wp = zeros(nx);  Ys = zeros(nu,nx);  params = [];
    for k = 0:dW
        Wc{k+1} = sdpvar(nx,nx);
        Ws = Ws + Wc{k+1}*s^k;  Wp = Wp + Wc{k+1}*s_plus^k;
        params = [params; Wc{k+1}(:)];
    end
    for k = 0:dY
        Yc{k+1} = sdpvar(nu,nx,'full');
        Ys = Ys + Yc{k+1}*s^k;
        params = [params; Yc{k+1}(:)];
    end
    D = sdpvar(nw, nw);  t = sdpvar(1);   % D: symmetric by default in YALMIP; D > 0 follows from F > 0 (diagonal block)
    params = [params; D(:); t];

    % RCCM condition (38a) on the box X, and W > 0 (38b): on X directly, on the rest of X_M through the block W(s+) of F
    AWBY = A_s*Ws + B*Ys;
    nF   = 2*nx + nw;
    F = [Wp, AWBY, G; AWBY', (1-alpha)*Ws, zeros(nx,nw); G', zeros(nw,nx), D];
    [S1,c1] = sos_matrix([s;r], nF, degm(degF));
    [S2,c2] = sos_matrix([s;r], nF, degm(degF));
    [S3,c3] = sos_matrix(s, nx, degm(dW));
    cons = [sos(F - eps_F*eye(nF) - S1*g_s - S2*g_r), sos(S1), sos(S2), ...
            sos(Ws - eps_W*eye(nx) - S3*g_s), sos(S3)];
    
    % normalization (38c)
    for v = 1:size(W_hat, 2)                                           
        cons = [cons, W_hat(:,v)'*D*W_hat(:,v) <= 1];
    end
    params = [params; c1; c2; c3];

    % state tightening bound (38d): t >= L_x(j,:) W(s) L_x(j,:)' on |s| <= 1, for each state constraint j
    for j = 1:4
        [sig_x, coef_sig_x] = polynomial(s, degm(dW));               % scalar SOS multiplier for g_s
        cons = [cons, sos(t - L_x(j,:)*Ws*L_x(j,:)' - sig_x*g_s), sos(sig_x)];
        params = [params; coef_sig_x];
    end

    % input tightening bound (38e): [t, L_u Y(s); (L_u Y(s))', W(s)] >= 0 on |s| <= 1, for each input constraint j
    for j = 1:2
        [S_u, coef_S_u] = sos_matrix(s, nx+1, degm(max(dY,dW)));     % matrix SOS multiplier for g_s
        cons = [cons, sos([t, L_u(j,:)*Ys; (L_u(j,:)*Ys)', Ws] - S_u*g_s), sos(S_u)];
        params = [params; coef_S_u];
    end

    sol = solvesos(cons, t, sdpsettings('solver','mosek','verbose',0), params);
    if sol.problem ~= 0
        fprintf('lambda = %.2f: not solved (%s)\n', lambda, sol.info);  continue
    end
    Wk = cellfun(@value, Wc, 'UniformOutput', false);
    Yk = cellfun(@value, Yc, 'UniformOutput', false);
    D_v = value(D);

    % a-posteriori grid check of the RCCM condition
    minF = inf;
    for sv = s_chk
        Wv  = polymat_eval(Wk, sv);
        AWv = A_num(th_dom*sv)*Wv + B*polymat_eval(Yk, sv);
        for rv = r_chk
            Fv = [polymat_eval(Wk, sv + Ts*om_max/th_dom*rv), AWv, G; ...
                  AWv', (1-alpha)*Wv, zeros(nx,nw); G', zeros(nw,nx), D_v];
            minF = min(minF, min(eig((Fv+Fv')/2)));
        end
    end
    if minF < 0
        fprintf('lambda = %.2f: rejected (min eig F = %.2e on the grid)\n', lambda, minF);  continue
    end

    % tube size and tightening constants (Remark 1)
    b_D = max(sum(W_v .* (D_v*W_v), 1));                               % b = max_{w in W} w' D w (vertex)
    delta_max = sqrt(b_D/alpha);
    cx = zeros(4,1);  cu = zeros(2,1);
    for th = th_grid
        Wv = polymat_eval(Wk, th/th_dom);  Kv = polymat_eval(Yk, th/th_dom)/Wv;
        cx = max(cx, sqrt(diag(L_x*Wv*L_x')));
        cu = max(cu, sqrt(diag(L_u*Kv*Wv*Kv'*L_u')));
    end
    tight = [cx; cu]*delta_max;
    fprintf('lambda = %.2f (alpha = %.4f): tightening omega %.3f, theta %.3f, u %.3f\n', ...
            lambda, alpha, max(tight(1:2)), max(tight(3:4)), max(tight(5:6)));

    if max(tight) < best.t
        best = struct('t', max(tight), 'alpha', alpha, 'Wk', {Wk}, 'Yk', {Yk}, 'D', D_v, ...
                      'delta_max', delta_max, 'cx', cx, 'cu', cu);
    end
end
if isinf(best.t), error('SOS infeasible for all lambda'); end

%% Result
alpha = best.alpha;  Wk = best.Wk;  Yk = best.Yk;  D_v = best.D;  delta_max = best.delta_max;
cx_rows = best.cx*delta_max;  cu_rows = best.cu*delta_max;    % tightening c_j*delta_max (fraction of bound)
beta = alpha;                                                   % name used by the MPC scripts

W_fun = @(th) polymat_eval(Wk, th/th_dom);
Y_fun = @(th) polymat_eval(Yk, th/th_dom);
K_fun = @(th) Y_fun(th)/W_fun(th);
M_fun = @(th) inv(W_fun(th));

% constants of Assumption 4, evaluated for the synthesized W on a dense grid of theta
th_M = th_dom + Ts*om_max;                    % X_M: |theta| <= theta_max + Ts*omega_max
eW   = cell2mat(arrayfun(@(th) eig(W_fun(th)), linspace(-th_dom, th_dom, 2001), 'UniformOutput', false));   % on X
eW_M = cell2mat(arrayfun(@(th) eig(W_fun(th)), linspace(-th_M, th_M, 2001), 'UniformOutput', false));       % on X_M
m_bar = 1/min(eW_M(:));  m_low = 1/max(eW(:));  % (7a): m_low I <= M(x) on X, (7b): M(x) <= m_bar I on X_M

fprintf('\nalpha = %.4f, D = %s, delta_max = %.4f, m_low = %.4g, m_bar = %.4g\n', ...
        alpha, mat2str(D_v, 4), delta_max, m_low, m_bar);
fprintf('tightening: omega %.1f%%, theta %.1f%%, u %.1f%%\n', ...
        100*max(cx_rows(1:2)), 100*max(cx_rows(3:4)), 100*max(cu_rows));

%% Contraction rate for the SAME M, K (scheme T3, Sasfi et al.)
% rho_c: largest rate with A_cl' M(x+) A_cl <= (1 - rho_c) M(x) on the grid (generalized eigenvalue)
lam = 0;
for th = th_grid
    Mx = M_fun(th);  Acl = A_num(th) + B*K_fun(th);
    for om = linspace(-om_max, om_max, 81)
        Mp  = M_fun(th + Ts*om);  S = Acl'*Mp*Acl;
        lam = max(lam, max(real(eig((S+S')/2, (Mx+Mx')/2))));
    end
end
rho_c = 1 - lam;
fprintf('T3 (same M, K): rho_c = %.4f (alpha = %.4f)\n', rho_c, alpha);

%% Save (W_fun, Y_fun need polymat_eval on the path: written to the same folder)
if ~isfolder(fullfile(pwd, save_dir)), mkdir(save_dir); end
save(fullfile(save_dir, 'rccm.mat'), 'W_fun', 'Y_fun', 'K_fun', 'M_fun', 'f_hat', 'f_nl', 'A_num', ...
     'p_fun', 'dp_fun', 'beta', 'delta_max', 'G', 'cx_rows', 'cu_rows', 'L_x', 'L_u', ...
     'Ts', 'th_max', 'u_max', 'th_dom', 'om_max', 'w_bar', 'm_bar', 'rho_c');
fid = fopen(fullfile(save_dir, 'polymat_eval.m'), 'w');
fprintf(fid, 'function Mv = polymat_eval(C, z)\n    Mv = zeros(size(C{1}));\n');
fprintf(fid, '    for k = 0:numel(C)-1, Mv = Mv + C{k+1}*z^k; end\nend\n');
fclose(fid);

%% Local functions
function [S, coefs] = sos_matrix(z, m, d)
% symmetric m x m polynomial matrix in z of degree d
    P = cell(m);  coefs = [];
    for i = 1:m
        for j = i:m
            [P{i,j}, c] = polynomial(z, d);  P{j,i} = P{i,j};
            coefs = [coefs; c];
        end
    end
    S = [];
    for i = 1:m, S = [S; [P{i,:}]]; end
end

function Mv = polymat_eval(C, z)
% sum_k C{k+1} z^k
    Mv = zeros(size(C{1}));
    for k = 0:numel(C)-1, Mv = Mv + C{k+1}*z^k; end
end