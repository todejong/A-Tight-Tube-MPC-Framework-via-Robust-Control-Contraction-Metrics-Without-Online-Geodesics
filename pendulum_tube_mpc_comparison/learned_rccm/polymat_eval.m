function Mv = polymat_eval(C, z)
    Mv = zeros(size(C{1}));
    for k = 0:numel(C)-1, Mv = Mv + C{k+1}*z^k; end
end
