function [X2,Y2,FRF,freq,coh] = time2frf_h1(x,y,fs,fl,fh,df,window)
%TIME2FRF_H1 - H1 estimation of FRF using a Hanning window.
%   [X2,Y2,FRF,freq,coh] = time2frf_h1(x,y,fs,fl,fh,df,window)
% x, y     : unsynchonised input/output data vector
% fs       : measurement sampling frequency
% fl, fh   : lowest and highest frequencies of excitation [Hz]
% df       : frequency resolution [Hz] (window length = fs/df samples)
% window   : window selection flag (0:rec,1:hanning,2:cheby,3:triang)
% FRF      : FRF-matrix [H11...H1m H21...Hlm]
% freq     : spectral lines of measured frf
% coh      : multiple coherence of frf
% X/Y      : output/input spectrum
% Author   : Thomas Beauduin, KULeuven
%            PMA division, February 2014
%%%%%
[~,m] = size(x);
[nroft,l] = size(y);
nrofs = fs/df;
nrofp = floor(nroft/nrofs);
kl = round(fl/df); kh = round(fh/df);   % first & last DFT line of the band
freq = (kl:kh)'*df;
nroff = kh-kl+1;

% Window Calculation
switch window
    case 0, win = ones(nrofs,1);    % rectangular window
    case 1, win = hanning(nrofs);   % hanning window
    case 2, win = chebwin(nrofs);   % Chebyshev window
    case 3, win = bartlett(nrofs);  % triangular window
end
winX = kron(win(:),ones(1,m));
winY = kron(win(:),ones(1,l));

% Windowed FFT
X = zeros(nroff,m*nrofp);
Y = zeros(nroff,l*nrofp);
for k=1:nrofp
  Xk = fft(x(1+(k-1)*nrofs:k*nrofs,:).*winX);
  Yk = fft(y(1+(k-1)*nrofs:k*nrofs,:).*winY);
  X(:,1+(k-1)*m:k*m) = Xk(kl+1:kh+1,:);
  Y(:,1+(k-1)*l:k*l) = Yk(kl+1:kh+1,:);
end

% Calculate FRF & COH
coh = zeros(nroff,l);
FRF = zeros(nroff,m*l);
Y2 = zeros(l*length(freq),l);
X2 = zeros(m*length(freq),m);
Xk = zeros(m,nrofp); Yk = zeros(l,nrofp);
for k=1:nroff
  for i=1:nrofp
    Xk(:,i) = X(k,1+(i-1)*m:i*m).';
    Yk(:,i) = Y(k,1+(i-1)*l:i*l).';
  end
  XkXk = Xk*Xk';
  YkYk = Yk*Yk';
  
  H1kt = ((Yk*Xk')*inv(XkXk)).';
  H1k = H1kt.';
  FRF(k,:) = H1kt(:).';
  for i=1:l
    coh(k,i) = real((H1k(i,:)*XkXk*H1k(i,:)')/YkYk(i,i));
  end
  X2(1+m*(k-1):m*k,:) = XkXk;
  Y2(1+l*(k-1):l*k,:) = YkYk;

end
end