function md = robot_model(A, B0, B)
% SafEDMD predictor of the robot, projected on the state (Higuchi-Sato (19)):
%   f(x,u) = [I 0](A Phi(x) + B0 u + sum_i u_i (B_i - A) Phi(x)),  Phi(x) = [x; y; th; sin th; cos th - 1]
% md.f : single (x, u), also for CasADi symbols
Ibar = [eye(3), zeros(3, 2)];
Phi  = @(x) [x(1); x(2); x(3); sin(x(3)); cos(x(3)) - 1];
md.Phi = Phi;
md.f   = @(x, u) Ibar*(A*Phi(x) + B0*u + (B{1}-A)*Phi(x)*u(1) + (B{2}-A)*Phi(x)*u(2) + (B{3}-A)*Phi(x)*u(3));
end
