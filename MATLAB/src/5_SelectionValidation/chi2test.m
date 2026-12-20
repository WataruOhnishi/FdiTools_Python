function [err,var,tag] = chi2test(X,Y,freq,FRF,sCR,SYS)
% CHI2TEST - Identification Chi-Squares test (MIMO).
%   [err,var,tag] = chi2test(X,Y,freq,FRF,sCR,SYS)
% X,Y,freq  : Input & output frequency domain data
% FRF       : Measurement Frequncy Response Matrix
% sCR       : per-component (real/imag) std of the measured FRF, as returned
%             by time2frf_ml (UserData.sCR = sG/sqrt(2))
% SYS       : structured estimated models for comparison
% err,tag   : absolute error between tag model and data
% var       : absolute 95% chi^2 confidence bounds
% Author    : Thomas Beauduin, KULeuven, PMA division, 2014
%%%%%
nrofi = size(X,2);                  % number of inputs
nrofo = size(Y,2);                  % number of outputs
nroff = length(freq(:));            % number of frequency lines
nrofh = nrofi*nrofo;                % number of transfer functions
nrofm = length(struct2cell(SYS));   % number of system models

% Calculation of 95% chi2 confidence bounds
% |FRF-FRFsys|^2/sCR^2 is chi^2 distributed with 2 degrees of freedom, so
% the 95% bound is chi2inv(0.95,2)*sCR^2 = -2*log(0.05)*sCR^2.
model_c = struct2cell(SYS);
N_alfa = -2*log(1-0.95);            % = 5.9915
var = zeros(nroff,nrofh);
for h=1:nrofh
    var(:,h) = N_alfa*sCR(:,h).^2;
end

% Calculation of residual modelling error
tag = cell(nrofm,nrofh);
err = zeros(nroff,nrofm,nrofh);
srt = zeros(nroff,nrofm,nrofh);
cnt = zeros(nrofm,nrofh);
for h=1:nrofh
    i = ceil(h/nrofo); o = h-(i-1)*nrofo;
    for m=1:nrofm
        FRFsys = squeeze(freqresp(model_c{m}(o,i),freq*2*pi));
        err(:,m,h) = abs(FRF(:,h)-FRFsys).^2;
        for f=1:nroff
            if err(f,m,h) > var(f,h)
                cnt(m,h) = cnt(m,h)+1;
                srt(f,m,h) = err(f,m,h) - var(f,h);
            end
        end
    end
    [~,index] = sort(mean(srt(:,:,h),1).*cnt(:,h)','descend');
    err(:,:,h) = err(:,index,h);
    tag(:,h) = fieldnames(SYS);
    tag(:,h) = tag(index,h);
end
