function X=t2f(x,N)
%T2F Fourier serie coefficients from time domain signals.
%
% x     : Matrix containing the time signals
% N     : Number of required time samples. If omitted, the next power of
%         two is used and x is ZERO-PADDED: for a periodic signal pass
%         N = number of samples of an integer number of periods, otherwise
%         the spectrum leaks.
% X     : Matrix of Fourier coefficients, lines 0..N/2-1. Scaled as a
%         Fourier series (2/N*fft; a sine of amplitude A gives |X| = A),
%         not as the 1/sqrt(N) DFT of Pintelon & Schoukens eq. (2-2).
% Author: Thomas Beauduin, KULeuven 2014

if nargin==1
   [rowno,colno]=size(x);
   Ndummy=max(rowno,colno);
   N=2;
   while Ndummy>N, N=N*2; end
end
X = fft(x,N);
X = [X(1,:);2*X(2:floor(N/2),:)]/N;

