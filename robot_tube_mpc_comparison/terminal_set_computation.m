close all; clear all; clc;
% Terminal ingredients (terminal set, terminal control law, terminal cost) with the sNMPC toolbox for
% the SafEDMD predictor F_tilde and the constraints TIGHTENED by c_j*delta_max of OUR design (T1, T2).
%   -> terminal_ingredients/terminal_ingredients.mat
% Requires: sNMPC toolbox, YALMIP, MOSEK, IPOPT, MPT3.
addpath('learned_rccm');
addpath(fullfile('..', 'sNMPC-main', 'sNMPC_Toolbox')); % make sure to download this folder and put it in the correct folder (see readme file)
load(fullfile('learned_rccm', 'rccm.mat'));   % A, B0, B, Ibar, Phi, cx_rows, cu_rows, c_obs, delta_max, ...
x_ref = zeros(3,1);                                 % target, x = [x; y; theta]
if ~isfolder(fullfile(pwd, 'terminal_ingredients')), mkdir('terminal_ingredients'); end
name = 'terminal_ingredients';
f_out = fullfile('terminal_ingredients', [name '.mat']);
if isfile(f_out), delete(f_out); end                % never leave an old set behind if this script fails

tx = cx_rows;   tu = cu_rows;                       % tightening c_j*delta_max as fraction of the bound
if any([tx; tu] >= 1), error('%s: tightening >= 100%%, no terminal set possible.', name); end

% predictor F_tilde(x,u) = [I 0](A Phi(x) + B0 u + sum_i u_i (B_i - A) Phi(x)), Higuchi-Sato (19)
f_hat = @(x,u) Ibar*(A*Phi(x) + B0*u + (B{1}-A)*Phi(x)*u(1) + (B{2}-A)*Phi(x)*u(2) + (B{3}-A)*Phi(x)*u(3));

% system (x_ref = 0 and F_tilde(0,0) = 0, so no coordinate shift is needed)
syms x1 x2 x3 u1 u2 u3 real
xs = [x1; x2; x3];  us = [u1; u2; u3];
sys = struct();
sys.Ts = Ts;  sys.x = xs;  sys.u = us;  sys.n = 3;  sys.m = 3;
sys.fx   = f_hat(xs, zeros(3,1));
sys.fu   = jacobian(f_hat(xs, us), us);             % input matrix G(x), exact since F_tilde is affine in u
sys.xdot = sys.fx + sys.fu*sys.u;
sys.x_high =  x_max.*(1 - tx(1:3));                 % rows: +x, +y, +theta, -x, -y, -theta
sys.x_low  = -x_max.*(1 - tx(4:6));
sys.u_high =  u_max.*(1 - tu(1:3));
sys.u_low  = -u_max.*(1 - tu(4:6));

% toolbox parameters (linear terminal control law), Q and R as in the MPC
p = struct('M', 1, 'N', 1, 'Q', eye(3), 'R', 1e-3*eye(3), 'kappaj', 0.05, 'vscale', 1, ...
           'rho', 2, 'gridpoints', 5, 'a_bar_max', 1e6, 'tol', 1e-3);
Mode   = 1;
opt_L  = sdpsettings('solver', 'mosek', 'verbose', 0);
opt_NL = sdpsettings('solver', 'ipopt', 'verbose', 0);  opt_NL.usex0 = 1;

sys = get_ABHessian(sys);
[P_c, K_c, alpha_T] = solve_LMIs(sys, p, Mode, opt_L);
gam = solve_nlp_bisection(sys, p, P_c, K_c, alpha_T, Mode, opt_NL);

K     = K_c{1};                 % terminal control law u = K (x - x_ref)
P_set = P_c{1}/gam;             % terminal set X_T = {x : (x - x_ref)' P_set (x - x_ref) <= 1}
P_f   = P_c{1}/alpha_T;         % terminal cost (x - x_ref)' P_f (x - x_ref)

%% Largest sublevel set of the SAME terminal cost with the SAME terminal law u = K x 
% rescale the terminal set by performing a grid test of all conditions (constraint + decrease)
Pinv   = inv(P_set);
s_box  = min((1 - tx)./sqrt(diag(L_x*Pinv*L_x')));              % (a) states
s_inp  = min((1 - tu)./sqrt(diag(L_u*K*Pinv*K'*L_u')));         % (a) inputs
r_T    = sqrt(max(eig(Pinv(1:2,1:2))));
clear_ = vecnorm(obs_o' - x_ref(1:2), 2, 1)' - obs_r - c_obs*delta_max;
if any(clear_ <= 0), error('%s: the target lies inside a tightened obstacle.', name); end
s_obs  = min(clear_)/r_T;                                        % (b)
s_max  = 0.99*min([s_box, s_inp, s_obs]);

Pr  = sqrtm(Pinv);                                               % x = s Pr d, ||d|| <= 1
dec = @(x) f_hat(x, K*x)'*P_f*f_hat(x, K*x) - x'*P_f*x + x'*p.Q*x + (K*x)'*p.R*(K*x);
[ph_, t_] = meshgrid(linspace(0, 2*pi, 37), linspace(-1, 1, 21));
D_ = [sqrt(1 - t_(:)'.^2).*cos(ph_(:)'); sqrt(1 - t_(:)'.^2).*sin(ph_(:)'); t_(:)'];   % unit sphere
worst_dec = @(sc) max(arrayfun(@(n) max(arrayfun(@(r) dec(sc*r*Pr*D_(:,n)), linspace(0.05, 1, 20))), 1:size(D_,2)));
s_T = s_max;
while worst_dec(s_T) > 0 && s_T > 1e-3, s_T = 0.8*s_T; end        % largest checked level <= s_max
if worst_dec(s_T) > 0, error('%s: no level found for which the decrease holds.', name); end
fprintf('%s: level scale s = %.3f (limits: states %.2f, inputs %.2f, obstacles %.2f; decrease checked)\n', ...
        name, s_T, s_box, s_inp, s_obs);
fprintf('%s: position radius %.4f m -> %.4f m\n', name, r_T, s_T*r_T);
P_set = P_set/s_T^2;

Pinv_T = inv(P_set);
fprintf('\n---- for the paper ----\n');
fprintf('terminal set: position radius %.3f m, heading half-width %.3f rad, level scale s = %.2f, K = diag(%s)\n', ...
        sqrt(max(eig(Pinv_T(1:2,1:2)))), sqrt(Pinv_T(3,3)), s_T, mat2str(diag(K)', 3));
save(f_out, 'K', 'P_f', 'P_set');