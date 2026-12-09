close all; clear all; clc;
% RCCM synthesis (Problem 3) for the omni-directional robot with the SafEDMD bilinear Koopman
% W is defined as a constant metric and Y as a polynomial matrix,

%% Model (SafEDMD, [32, Sec. II-B, IV-B])
load(fullfile('learned_model', 'robot_model.mat'), 'A', 'B0', 'B', 'Ts', 'x_max', 'u_max', 'w_bar_box');
nx = 3;  nu = 3;  nz = 5;
th_max = x_max(3);
Ibar   = [eye(nx), zeros(nx, nz-nx)];                    % reprojection [I 0]
Phi    = @(x) [x(1); x(2); x(3); sin(x(3)); cos(x(3))-1];
obs_o  = [-0.5 -1.2; -0.7 -0.4; 0.4 -1.1];  obs_r = [0.3; 0.3; 0.2];

dY = 2;                                                    % degree of Y(s, c)
lambda_list = [0.1 0.25 0.5 1 1.5 2 3];                    % alpha = 1 - exp(-2*lambda*Ts)
save_dir = 'learned_rccm';

% Jacobians of F_tilde(x,u) = Ibar*(A z + B0 u + sum_i u_i (B_i - A) z), z = Phi(x)
Au  = @(u) A + (B{1}-A)*u(1) + (B{2}-A)*u(2) + (B{3}-A)*u(3);
dPh = @(s,c) [eye(nx); 0 0 c; 0 0 -s];                     % dPhi/dx
Bz  = @(z) [B0(:,1) + (B{1}-A)*z, B0(:,2) + (B{2}-A)*z, B0(:,3) + (B{3}-A)*z];
Jx  = @(s,c,u) Ibar*Au(u)*dPh(s,c);                         % dF_tilde/dx (affine in u)
Ju  = @(p,s,c) Ibar*Bz([p; s; c-1]);                        % dF_tilde/du (affine in p = [x;y;theta])

%% Disturbance: theta+ = theta + Ts*u3 is exact, so w acts on x, y only
% Disturbance model, (1) and (4): x_{k+1} = f(x_k,u_k) + G w_k with box W = {|w_i| <= w_bar_i}
G     = [1 0; 0 1; 0 0];                 % mismatch acts on (p_x, p_y) only, G = [e1 e2] (Sec. VII-C, Table II)
nw    = size(G, 2);                      % number of disturbances (2 in this case)
w_bar = w_bar_box(1:2);                  % empirical bound w_bar in (4); theta row ~0 since theta_{k+1} is predicted exactly
fprintf('w_bar = [%.4g; %.4g] (theta row: %.2g)\n', w_bar, w_bar_box(3));

% Vertices of W for (38c): w'Dw is even in w, so only one of each pair +/- w_v is needed
P_sg  = dec2bin(0:2^nw-1, nw) - '0';     % all 2^nw sign patterns (0/1)
P_sg  = 1 - 2*P_sg(P_sg(:,1) == 0, :);   % keep patterns with first sign +, map 0/1 -> +1/-1
Wd_v  = (P_sg .* w_bar(:)')';            % vertices w_v in vert(W), up to sign (we need only 2 because the box is symmetric)
W_hat = Wd_v / norm(w_bar);              % normalized vertices w_hat_v = w_v/||w_bar||, Problem 3 and Remark 5

%% Corners: of U, and of the (x, y, theta) box only if F_tilde's u-Jacobian depends on them
U_c = (1 - 2*(dec2bin(0:2^nu-1, nu) - '0'))' .* u_max;      % 3 x 8

dep = max(abs([B{1}(1:nx,1:nx)-A(1:nx,1:nx), B{2}(1:nx,1:nx)-A(1:nx,1:nx), B{3}(1:nx,1:nx)-A(1:nx,1:nx)]), [], 'all');
if dep < 1e-9
    P_c = zeros(nx, 1);  
else
    P_c = (1 - 2*(dec2bin(0:2^nx-1, nx) - '0'))' .* x_max;  
end
fprintf('dependence of dF/du on (x,y,theta): %.2e -> %d state corners\n', dep, size(P_c,2));

%% Constraints L_x x - 1 <= 0, L_u u - 1 <= 0
L_x = [diag(1./x_max); -diag(1./x_max)]; % state constraints h(x) = L_x x <= 1 (2a)
L_u = [diag(1./u_max); -diag(1./u_max)]; % state constraints h(x) = L_u u <= 1 (2b)

%% SOS setup: W constant, Y polynomial in (s,c) = (sin theta, cos theta), exact on the arc (Sec. VII-C)
eps_F = 1e-6;  eps_W = 1e-6;             % strictness margins for (12) and (38b)
s = sdpvar(1);  c = sdpvar(1);           % s = sin(theta), c = cos(theta)
g_arc = c - cos(th_max);                 % >= 0 <=> |theta| <= th_max (S-procedure multiplier)
h_cir = s^2 + c^2 - 1;                   % = 0 on the unit circle (free multiplier)
E = [];                                  % exponents (i,j) of the monomials s^i c^j of Y, i + j <= dY
for i = 0:dY, for j = 0:dY-i, E = [E; i j]; end, end
degF = dY + 1;                           % degree of F: B*Y, with B affine in (s,c)
dm   = 2*ceil(degF/2) - 2;               % degree of multiplier S, so that deg(S*g_arc) <= degF
th_grid = linspace(-th_max, th_max, 241);
best = struct('t', inf);                 % line search over alpha (Remark 4)

%% Line search over the contraction rate
for lambda = lambda_list
    alpha = 1 - exp(-2*lambda*Ts); % contraction rate 

    W  = sdpvar(nx, nx); % constant metric
    Yc = cell(size(E,1), 1);  Ys = zeros(nu, nx);  params = [];
    for k = 1:size(E,1)
        Yc{k} = sdpvar(nu, nx, 'full');
        Ys = Ys + Yc{k}*s^E(k,1)*c^E(k,2);
        params = [params; Yc{k}(:)];
    end
    D = sdpvar(nw, nw);  t = sdpvar(1);
    params = [params; W(:); D(:); t];

    % RCCM condition (eqn:metric_inequality): W(x+) = W, one SOS condition per corner
    cons = [W - eps_W*eye(nx) >= 0];
    nF = 2*nx + nw;
    for kp = 1:size(P_c,2)
        for ku = 1:size(U_c,2)
            AWBY = Jx(s,c,U_c(:,ku))*W + Ju(P_c(:,kp),s,c)*Ys;
            F = [W, AWBY, G; AWBY', (1-alpha)*W, zeros(nx,nw); G', zeros(nw,nx), D];
            [S1,c1] = sos_matrix([s;c], nF, dm);
            [T1,c2] = sos_matrix([s;c], nF, dm);            % free multiplier (equality)
            cons = [cons, sos(F - eps_F*eye(nF) - S1*g_arc - T1*h_cir), sos(S1)];
            params = [params; c1; c2];
        end
    end

    % normalization (38c)
    for v = 1:size(W_hat, 2)                                % normalization (eqn:rccm_norm)
        cons = [cons, W_hat(:,v)'*D*W_hat(:,v) <= 1];
    end

    % --- Tightening bound t, Problem 3; by Prop. 2, c^x_j, c^u_j <= sqrt(t) ---
    % (38d) state box rows (normalized, Remark 5): W constant, so a plain LMI
    for j = 1:size(L_x,1)
        cons = [cons, t >= L_x(j,:)*W*L_x(j,:)'];
    end

    % (38d) obstacles: unit gradient in (p_x,p_y), any direction -> t*I >= W_pp/x_max^2
    cons = [cons, t*eye(2) - W(1:2,1:2)/x_max(1)^2 >= 0];
    
    % (38e) inputs: Y(s,c), imposed on the arc via the S-procedure (S_j SOS, T_j free)
    for j = 1:size(L_u,1)
        Mj = [t, L_u(j,:)*Ys; (L_u(j,:)*Ys)', W];
        [Sj,cj] = sos_matrix([s;c], nx+1, 2*ceil(dY/2) - 2);   % multiplier of g_arc
        [Tj,dj] = sos_matrix([s;c], nx+1, 2*ceil(dY/2) - 2);   % multiplier of h_cir
        cons = [cons, sos(Mj - Sj*g_arc - Tj*h_cir), sos(Sj)];
        params = [params; cj; dj];
    end

    sol = solvesos(cons, t, sdpsettings('solver','mosek','verbose',0), params);
    if sol.problem ~= 0
        fprintf('lambda = %.2f: not solved (%s)\n', lambda, sol.info);  continue
    end
    Wval = value(W);  Yk = cellfun(@value, Yc, 'UniformOutput', false);  D_v = value(D);
    Yth = @(th) trig_poly_eval(Yk, E, th);

    % a-posteriori grid check of the RCCM condition (theta grid, all corners)
    minF = inf;
    for th = th_grid
        for kp = 1:size(P_c,2)
            for ku = 1:size(U_c,2)
                AWv = Jx(sin(th),cos(th),U_c(:,ku))*Wval + Ju(P_c(:,kp),sin(th),cos(th))*Yth(th);
                Fv  = [Wval, AWv, G; AWv', (1-alpha)*Wval, zeros(nx,nw); G', zeros(nw,nx), D_v];
                minF = min(minF, min(eig((Fv+Fv')/2)));
            end
        end
    end
    if minF < 0
        fprintf('lambda = %.2f: rejected (min eig F = %.2e on the grid)\n', lambda, minF);  continue
    end

    % tube size and tightening constants (Remark 1)
    b_D = max(sum(Wd_v .* (D_v*Wd_v), 1));                     % b = max_{w in W} w' D w (vertex)
    delta_max = sqrt(b_D/alpha);
    cx  = sqrt(diag(L_x*Wval*L_x'));                          % constant W
    cob = sqrt(max(eig(Wval(1:2,1:2))));                      % obstacles h = r - ||p - o||
    cu  = zeros(size(L_u,1),1);
    for th = th_grid
        Yv = Yth(th);
        cu = max(cu, sqrt(diag(L_u*Yv/Wval*Yv'*L_u')));       % K W K' = Y W^-1 Y'
    end
    tight = [cx; cu; cob/x_max(1)]*delta_max;
    fprintf('lambda = %.2f (alpha = %.4f): tightening x,y %.3f, theta %.3f, u %.3f, obstacles %.3f m\n', ...
            lambda, alpha, max(tight([1 2 4 5])), max(tight([3 6])), max(tight(7:12)), cob*delta_max);

    if max(tight) < best.t
        best = struct('t', max(tight), 'alpha', alpha, 'W', Wval, 'Yk', {Yk}, 'D', D_v, ...
                      'delta_max', delta_max, 'cx', cx, 'cu', cu, 'cob', cob);
    end
end
if isinf(best.t), error('SOS infeasible for all lambda'); end

%% Result
alpha = best.alpha;  W_c = best.W;  Yk = best.Yk;  D_v = best.D;  delta_max = best.delta_max;
cx_rows = best.cx*delta_max;  cu_rows = best.cu*delta_max;   % fraction of the bound
c_obs   = best.cob;                                           % obstacle tightening c_obs*delta [m]
beta = alpha;

Y_fun = @(x) trig_poly_eval(Yk, E, x(3));
K_fun = @(x) Y_fun(x)/W_c;
m_bar = 1/min(eig(W_c));  m_low = 1/max(eig(W_c));

b_D = max(sum(Wd_v .* (D_v*Wd_v), 1));
fprintf('\n---- for the paper ----\n');
fprintf('alpha = %.4f, D = %s, b = max w''Dw = %.4g, delta_max = %.4g, m_low = %.4g, m_bar = %.4g\n', ...
        alpha, mat2str(D_v, 4), b_D, delta_max, m_low, m_bar);
fprintf('tightening at delta_max [%% of bound]: x,y %.2f, theta %.2f, u1/u2 %.2f, u3 %.2f;  obstacles c_obs*delta_max = %.2f cm\n', ...
        100*max(cx_rows([1 2 4 5])), 100*max(cx_rows([3 6])), 100*max(cu_rows([1 2 4 5])), 100*max(cu_rows([3 6])), ...
        100*c_obs*delta_max);

%% Save (K_fun needs trig_poly_eval on the path: written to the same folder)
if ~isfolder(fullfile(pwd, save_dir)), mkdir(save_dir); end
save(fullfile(save_dir, 'rccm.mat'), 'K_fun', 'W_c', ...
     'A', 'B0', 'B', 'Ibar', 'Phi', 'beta', 'delta_max', 'cx_rows', 'cu_rows', 'c_obs', ...
     'L_x', 'L_u', 'Ts', 'x_max', 'u_max', 'obs_o', 'obs_r', 'm_bar');
fid = fopen(fullfile(save_dir, 'trig_poly_eval.m'), 'w');
fprintf(fid, 'function Yv = trig_poly_eval(Yk, E, th)\n    Yv = zeros(size(Yk{1}));\n');
fprintf(fid, '    for k = 1:numel(Yk), Yv = Yv + Yk{k}*sin(th)^E(k,1)*cos(th)^E(k,2); end\nend\n');
fclose(fid);

%% Local functions
function [S, coefs] = sos_matrix(z, m, d)
% symmetric m x m polynomial matrix in z of degree d
    P = cell(m);  coefs = [];
    for i = 1:m
        for j = i:m
            [P{i,j}, cf] = polynomial(z, d);  P{j,i} = P{i,j};
            coefs = [coefs; cf];
        end
    end
    S = [];
    for i = 1:m, S = [S; [P{i,:}]]; end
end

function Yv = trig_poly_eval(Yk, E, th)
% sum_k Yk{k} sin(th)^E(k,1) cos(th)^E(k,2)
    Yv = zeros(size(Yk{1}));
    for k = 1:numel(Yk), Yv = Yv + Yk{k}*sin(th)^E(k,1)*cos(th)^E(k,2); end
end
