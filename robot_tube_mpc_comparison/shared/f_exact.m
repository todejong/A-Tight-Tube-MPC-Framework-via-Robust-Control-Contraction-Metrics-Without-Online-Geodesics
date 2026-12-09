function Xp = f_exact(X, U, Ts)
% true system: exact solution of the robot (49) for an input held constant over [0, Ts]
th = X(3);  w = U(3);  thp = th + w*Ts;
if abs(w) < 1e-9
    S = Ts*cos(th);  C = Ts*sin(th);
else
    S = (sin(thp) - sin(th))/w;  C = (cos(th) - cos(thp))/w;     % int cos, int sin
end
Xp = [X(1) + U(1)*S - U(2)*C;  X(2) + U(1)*C + U(2)*S;  thp];
end
