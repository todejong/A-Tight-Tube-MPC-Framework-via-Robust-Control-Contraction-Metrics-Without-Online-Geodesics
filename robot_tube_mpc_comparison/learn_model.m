%% learn_model.m
% SafEDMD bilinear Koopman model of the omni-directional robot, following
clear; clc; close all; rng(1);

%% Settings ([32, Sec. IV-B])
Ts    = 0.1;
d     = 10000;                 % training samples per constant input
n_val = 10000;                 % validation samples
x_max = [2; 2; 2*pi/3];        % |x|,|y| <= 2, |theta| <= 2pi/3
u_max = [2; 2; pi/3];          % |u1|,|u2| <= 2, |u3| <= pi/3
c_x = 4.2e-4;  c_u = 3.5e-3;   % their user-selected constants [32, (10)]
nx = 3; nu = 3;

Phi = @(X) [X(1,:); X(2,:); X(3,:); sin(X(3,:)); cos(X(3,:))-1];  % observables
M = 5;

F = @(X,U) f_exact(X,U,Ts);        % true system: exact zero-order-hold flow of (49)

%% 1) Data: constant inputs u in {0, e1, e2, e3}, states uniform on the box
U_bar = [zeros(nu,1), eye(nu)];
Xd = cell(1,nu+1); Yd = cell(1,nu+1);
for k = 1:nu+1
    Xd{k} = x_max .* (2*rand(nx,d) - 1);
    Yd{k} = F(Xd{k}, repmat(U_bar(:,k),1,d));
end

%% 2) SafEDMD regression [32, (6)]
A = Phi(Yd{1}) / Phi(Xd{1});                       % min ||Y0 - A X0||_F
b = zeros(M,nu); B = cell(1,nu);
for i = 1:nu
    bB = Phi(Yd{i+1}) / [ones(1,d); Phi(Xd{i+1})]; % min ||Y - [b B][1;Phi]||_F
    b(:,i) = bB(:,1);  B{i} = bB(:,2:end);
end
B0 = b;

% bilinear predictor [32, (7)] projected on the state coordinates [32, (19)]
F_tilde = @(X,U) pred(X,U,A,B0,B,Phi,nx);

%% 3) Validation: one-step state prediction error xi_x on X x U
Xv = x_max .* (2*rand(nx,n_val) - 1);
Uv = u_max .* (2*rand(nu,n_val) - 1);
xi = F(Xv,Uv) - F_tilde(Xv,Uv);                   % xi_x = x+ - F_tilde(x,u)
xi_norm = vecnorm(xi);
bound   = c_x*vecnorm(Phi(Xv)) + c_u*vecnorm(Uv); % their bound [32, (10)]

%% 4) w_bar for our framework (G = I)
w_bar_box  = max(abs(xi),[],2);    % box W: |w_i| <= w_bar_i

if ~isfolder(fullfile(pwd, 'learned_model')), mkdir('learned_model'); end
save(fullfile('learned_model', 'robot_model.mat'), 'A', 'B0', 'B', 'Ts', 'x_max', 'u_max', 'w_bar_box');
fprintf('\n---- for the paper (tab:parameters, Sec. robot) ----\n');
fprintf('w_bar = col(%.4f, %.4f) (theta row %.1e), coverage of the HS bound %.1f%%, d = %d, N_val = %d\n', ...
        w_bar_box(1), w_bar_box(2), w_bar_box(3), 100*mean(xi_norm < bound), d, n_val);

%% Functions
function Xp = f_exact(X,U,Ts)
% exact solution of (49) for a constant input over [0,Ts]
th = X(3,:); w = U(3,:); thp = th + w*Ts;
small = abs(w) < 1e-9; w(small) = 1;                       % avoid 0/0
S = (sin(thp)-sin(th))./w;  C = (cos(th)-cos(thp))./w;     % int cos, int sin
S(small) = Ts*cos(th(small));  C(small) = Ts*sin(th(small));
Xp = [X(1,:) + U(1,:).*S - U(2,:).*C;
      X(2,:) + U(1,:).*C + U(2,:).*S;
      thp];
end

function Xp = pred(X,U,A,B0,B,Phi,nx)
P  = Phi(X);
Pp = A*P + B0*U;
for i = 1:numel(B)
    Pp = Pp + (B{i} - A)*(U(i,:).*P);
end
Xp = Pp(1:nx,:);                                           % [I 0] reprojection [32, (19)]
end
