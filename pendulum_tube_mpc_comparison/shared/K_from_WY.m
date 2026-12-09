function K = K_from_WY(th, Wc, Yc)
% K(theta) = Y(theta) W(theta)^{-1}, vectorized: nx x numel(th), column j = K(th_j)'
th  = th(:)';
W11 = Wc{1,1}(th) + 0*th;   W12 = Wc{1,2}(th) + 0*th;   W22 = Wc{2,2}(th) + 0*th;
Y1  = Yc{1}(th) + 0*th;     Y2  = Yc{2}(th) + 0*th;
detW = W11.*W22 - W12.^2;
K = [ ( Y1.*W22 - Y2.*W12)./detW;
      (-Y1.*W12 + Y2.*W11)./detW ];
end
