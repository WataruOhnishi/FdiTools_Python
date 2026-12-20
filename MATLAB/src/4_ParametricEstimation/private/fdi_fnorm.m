function [freqn,ws] = fdi_fnorm(freq,cORd)
%FDI_FNORM - frequency normalisation for the parametric estimators.
%   [freqn,ws] = fdi_fnorm(freq,cORd)
% For a continuous-time model the powers of s = j*2*pi*f span many decades
% (s^8 at 2 kHz is 1e33), which ruins the conditioning of the normal
% equations (Pintelon & Schoukens 2012, Sec. 9.16 / Ch. 15). The estimators
% therefore work with the normalised variable s/ws,
%   ws = 2*pi*sqrt(fmin*fmax)   (geometric mean of the band, in rad/s),
% and FDI_FDENORM maps the identified model back to s.
% freqn : freq/ws, so that j*2*pi*freqn = s/ws
% ws    : scale factor; 1 for a discrete-time model (|z| = 1 needs none)
% The normalisation is idempotent: a normalised grid gives ws = 1, so the
% nested estimator calls (mlfdi -> lsfdi, ...) are not scaled twice.
%%%%%
freqn = freq; ws = 1;
if ischar(cORd) && cORd == 'd', return; end
fp = abs(freq(freq ~= 0));
if isempty(fp), return; end
ws = 2*pi*sqrt(min(fp)*max(fp));
if abs(ws-1) < 1e-9, ws = 1; return; end   % already normalised
freqn = freq/ws;
end
