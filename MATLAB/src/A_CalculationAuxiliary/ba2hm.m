function [Hm] = ba2hm(Bn,An,nrofi,nrofo,Ts)
%BA2HM - parameter matrices to transfer function array.
%   Hm = ba2hm(Bn,An,nrofi,nrofo)        % continuous-time model
%   Hm = ba2hm(Bn,An,nrofi,nrofo,Ts)     % discrete-time model, sample time Ts
%
% Bn,An     : nominator and denominator coefficient matrices
%             (descending powers of s, or of z when Ts is given)
% nrofi/o   : number of input & outputs of the system
% Ts        : sample time [s] of a discrete-time model (optional)
% Hm        : Transfer function matrix [nrofo x nrofi] (zpk)
% Author    : Thomas Beauduin, KULeuven, PMA, 2014
%%%%%
if nargin < 5 || isempty(Ts), Ts = 0; end
nrofh = nrofi*nrofo;             % number of transfer functions

for h=1:nrofh
    i = ceil(h/nrofo); o = h-(i-1)*nrofo;
    b = Bn(h,:); 
    z = roots(b); p = roots(An);
    k1 = find(b~=0,1);
    if isempty(k1), k = 0; else, k = b(k1)/An(1); end
    Hm(o,i) = zpk(z,p,k,Ts);
end

end
