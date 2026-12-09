close all; clear all; clc;
% Terminal ingredients (terminal set, terminal control law, terminal cost) with the sNMPC toolbox for
% the polynomial model f_hat and the constraints TIGHTENED by c_j*delta_max of OUR design (T1, T2)
% Requires: sNMPC toolbox, YALMIP, MOSEK, IPOPT, MPT3.

addpath('learned_rccm');  
addpath(fullfile('..', 'sNMPC-main', 'sNMPC_Toolbox')); % make sure to download this folder and put it in the correct folder (see readme file)

load(fullfile('learned_rccm', 'rccm.mat'));   % f_hat, cx_rows, cu_rows, Ts, th_max, om_max, u_max
x_up = [0; pi];                               % upright reference, x = [omega; theta]
if ~isfolder(fullfile(pwd, 'terminal_ingredients')), mkdir('terminal_ingredients'); end
name = 'terminal_ingredients';

tx = cx_rows;   tu = cu_rows;                 % tightening c_j*delta_max as fraction of the bound
if any([tx; tu] >= 1), error('%s: tightening >= 100%%, no terminal set possible.', name); end

% system in deviation coordinates z = x - x_up (the toolbox linearizes at the origin)
syms x1 x2 u real
sys = struct();
sys.Ts = Ts;  sys.x = [x1; x2];  sys.u = u;  sys.n = 2;  sys.m = 1;
sys.fx   = f_hat([x1; x2] + x_up, 0) - x_up;
sys.fu   = f_hat([0; 0], 1) - f_hat([0; 0], 0);
sys.xdot = sys.fx + sys.fu*sys.u;
sys.x_high = [ om_max*(1 - tx(1));  th_max*(1 - tx(3)) - pi];   % rows: +omega, -omega, +theta, -theta
sys.x_low  = [-om_max*(1 - tx(2)); -th_max*(1 - tx(4)) - pi];
sys.u_high =  u_max*(1 - tu(1));
sys.u_low  = -u_max*(1 - tu(2));

% toolbox parameters (linear terminal control law)
% sNMPC toolbox parameters (values as in its Example_inv_pendulum.m, except M)
p = struct('M', 1, ...                    % number of terminal sets (1: a single terminal set)
           'N', 1, ...                    % horizon of the toolbox's own simulation (not used here)
           'Q', diag([1 10]), 'R', 0.1, ...   % stage-cost weights, same as in the MPC
           'kappaj', 0.05, ...            % margin in the decrease condition, absorbs the nonlinear remainder
           'vscale', 1, ...               % region scaling for Modes 2 and 4 (not used for Mode 1)
           'rho', 2, ...                  % variation between terminal sets (not used for M = 1)
           'gridpoints', 5, ...           % random starting points for the nonlinear check per bisection step
           'a_bar_max', 1e6, ...          % upper bound on 1/alpha_T in the LMIs
           'tol', 1e-3);                  % tolerance of the bisection on the terminal-set level
Mode   = 1;                               % first-order approximation, linear terminal law u = K (x - x_ref)

opt_L  = sdpsettings('solver', 'mosek', 'verbose', 0);
opt_NL = sdpsettings('solver', 'ipopt', 'verbose', 0);  opt_NL.usex0 = 1;

sys = get_ABHessian(sys);
[P_c, K_c, alpha_T] = solve_LMIs(sys, p, Mode, opt_L);
gam = solve_nlp_bisection(sys, p, P_c, K_c, alpha_T, Mode, opt_NL);

K     = K_c{1};                 % terminal control law u = K (x - x_up)
P_set = P_c{1}/gam;             % terminal set X_T = {x : (x - x_up)' P_set (x - x_up) <= 1}
P_f   = P_c{1}/alpha_T;         % terminal cost (x - x_up)' P_f (x - x_up)
fprintf('%s: K = [%.4f %.4f], P_set = [%.4f %.4f; %.4f %.4f], P_f = [%.4f %.4f; %.4f %.4f]\n', ...
        name, K, P_set, P_f);

save(fullfile('terminal_ingredients', [name '.mat']), ...
     'K', 'P_f', 'P_set');
