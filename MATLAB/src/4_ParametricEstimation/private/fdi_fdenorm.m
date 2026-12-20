function Hm = fdi_fdenorm(Hm,ws)
%FDI_FDENORM - map a model identified in s/ws back to s.
%   Hm = fdi_fdenorm(Hm,ws)
% H(s) = Hn(s/ws): the poles and zeros are multiplied by ws and the gain by
% ws^(np-nz). Working on the zpk form avoids powers of ws on the polynomial
% coefficients. See FDI_FNORM.
%%%%%
if ws == 1, return; end
[z,p,k] = zpkdata(Hm);
for q = 1:numel(z)
    k(q) = k(q)*ws^(numel(p{q})-numel(z{q}));
    z{q} = z{q}*ws; p{q} = p{q}*ws;
end
Hm = zpk(z,p,k);
end
