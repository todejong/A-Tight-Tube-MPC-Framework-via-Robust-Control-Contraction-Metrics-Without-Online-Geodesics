function Yv = trig_poly_eval(Yk, E, th)
    Yv = zeros(size(Yk{1}));
    for k = 1:numel(Yk), Yv = Yv + Yk{k}*sin(th)^E(k,1)*cos(th)^E(k,2); end
end
