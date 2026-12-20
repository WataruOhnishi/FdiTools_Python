%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PARAMETRIC ESTIMATION:
% ----------------------
% Descr.:   Example of parametric system model estimation
%           from frequency-domain data with known noise model.
% System:   Conventional motor-bench with flexible coupling.
% Author:   Thomas Beauduin, KULeuven, PMA division, 2014
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all; close all; clc;
load('private/MultisineTypeA.mat');     % schoeder multisine experiment

% Time treatment: build an iodata container, then remove
% transients/offsets/trends (TypeA carries the multisine ms).
trans = 1;                      % number of transient periods
trend = 0;                      % period trend removal flag
input  = [iq_adx];              % input data to motor bench
output = [theta_mx,-theta_my];  % output data of motor bench

dat = iodata(output, input, 1/ms.harm.fs, 'Period', ms.nrofs, 'UserData', struct('ms', ms));
dat.InputName  = {'iq'};
dat.OutputName = {'theta_m','theta_l'};
dat = pretreat(dat, 'trans', trans, 'trend', trend);

% Non-parametric estimation of frf matrix data (keep time data for residuals)
Pest = time2frf_ml(dat, true);

% deterministric/stochastic estimation with non-parametric noise model
n=4;                        % model order of denominator polynomial
mh=[2;0]; ml=[0;0];         % model orders of numerator polynomial
relvar=1e-10;               % relative variation of costfunction (stop)
iter=5e2;                   % maximum number of iterations (stop)
GN = 0;                     % Levenberg-Marquardt optimization
cORd = 'c';                 % continuous model identifaction
FRF_W = ones(size(squeeze(Pest.resp)));   % least squares weighting function
relax = 1;                  % relaxation factor for btls estimation

% Deterministic method: non-linear least squares
[SYS.nls,SYS.wls] = nlsfdi(Pest,FRF_W,n,mh,ml,iter,relvar,GN,cORd);

% Stochastic method: maximum likelihood estimation
[SYS.ml,SYS.ls] = mlfdi(Pest,n,mh,ml,iter,relvar,GN,cORd);

% Stochastic method: bootstrapped total least squares
[SYS.btls,SYS.gtls] = btlsfdi(Pest,n,mh,ml,relax,iter,relvar,cORd);

% PART 5: SELECTION & VALIDATION
% Extract the raw arrays the validation tests need from the iodata/Pest
freq = Pest.freq;
fsHz = 1/dat.Ts;
x = dat.InputData;  y = dat.OutputData;
X   = Pest.UserData.X;   Y   = Pest.UserData.Y;
sX2 = Pest.UserData.sX2; sY2 = Pest.UserData.sY2; cXY = Pest.UserData.cXY;
sCR = Pest.UserData.sCR;
nrofo = size(Y,2);
FRFs = zeros(numel(freq),nrofo);
for o = 1:nrofo, FRFs(:,o) = squeeze(Pest.resp(o,1,:)); end
nrofp = nperiods(dat);          % number of measured periods

%% TEST 1: RESIDUALS
% Whiteness test: autocorrelation of the residual (G - G_model)/sigma_G over
% the frequency lags, with the 50% and 95% bounds of a white residual
% (Pintelon & Schoukens 2012, eq. 11-27..11-29). A model without model errors
% exceeds the bounds at about 50% / 5% of the lags, and its lag-0 value is ~1.
% NOTE: this motor bench is measured with a very low noise level, so every
% model is far above the bounds: the residual is not noise. It is partly a
% smooth model error of this 4th-order structure and partly a line-to-line
% ripple of the FRF (about 15 dB above the noise) that repeats in every period
% of the periodic excitation - as nonlinear distortions do (see Step_4) - and
% is therefore not part of the noise variance. See docs/Examples_Steps_SISO.md.
[lags,corr,cb50,frac50,tag,cb95,frac95] = residtest(x,y,freq,FRFs,SYS,sCR,fsHz);
for o = 1:nrofo
    figure
    semilogy(lags,corr(:,:,o),'.'), hold on
    semilogy(lags,cb95,'k',lags,cb50,'k--')
    title(strcat(tag(:,o),' -- p_{>95%}:',num2str(frac95(:,o),'%.0f'),...
          ' _ - _ p_{>50%}:',num2str(frac50(:,o),'%.0f')));
    legend([tag(:,o);'95% bound';'50% bound'],'Location','best');
    xlabel('Lag number'), ylabel('|residual autocorrelation|')
end
pause

%% TEST 2: COST FUNCTION
% Maximum-likelihood cost of every model against the 95% interval it would
% have if the residual were noise only (eq. 11-14). Logarithmic axis: the
% costs are orders of magnitude above the interval (model error / nonlinear
% distortion >> noise), but the ranking of the estimators is still visible.
[cost,intv,tag] = costtest(X,Y,freq,sX2,sY2,cXY,SYS,relax,nrofp);
figure
bar(cost,0.8), hold on, set(gca,'YScale','log')
line([0,size(cost,1)+1],[intv(2),intv(2)],'Color','k','LineStyle','--')
line([0,size(cost,1)+1],[intv(1),intv(1)],'Color','k','LineStyle','--','HandleVisibility','off')
    set(gca,'xticklabel',tag(:,1))
    title('Estimator Selection: Residual Cost'), ylabel('ML cost')
    legend('H_{11}','H_{12}','95% interval (noise only)','Location','best')
    ylim([intv(1)/3, max(cost(:))*3])
pause

%% TEST 3: CHI-SQUARES
% Chi^2 test of absolute modeling error: |G - G_model|^2 against its 95% bound
% for a residual that is noise only.
[confid,var,tag] = chi2test(X,Y,freq,FRFs,sCR,SYS);
figure
for o = 1:nrofo
    subplot(nrofo,1,o),loglog(freq,confid(:,:,o)), hold on, loglog(freq,var(:,o),'k')
    legend([tag(:,o);'95% bound'],'Location','best');
    ylabel(sprintf('|G - G_{model}|^2, output %d',o))
end
xlabel('Frequency [Hz]')
pause

%% SUMMARY: FRF, MODEL ERROR AND MEASUREMENT UNCERTAINTY (cf. PS2012 Fig. 11-8)
% The model error of the ML model is well below the FRF (the linear model
% describes the bench to within about -20 dB), but well above the measurement
% uncertainty sigma_G: what remains is not noise.
sG = Pest.UserData.sG;
Gml = zeros(numel(freq),nrofo);
for o = 1:nrofo, Gml(:,o) = squeeze(freqresp(SYS.ml(o,1),2*pi*freq)); end
figure
for o = 1:nrofo
    subplot(nrofo,1,o)
    semilogx(freq,dbm(FRFs(:,o)),freq,dbm(FRFs(:,o)-Gml(:,o)),freq,dbm(sG(:,o)),'k--')
    ylabel(sprintf('Output %d [dB]',o))
    if o == 1
        title('FRF, model error (ML) and measurement uncertainty')
        legend('FRF','|G - G_{ML}|',['\sigma_{' char(284) '}'],'Location','best')
    end
    fprintf('output %d: median model error %.1f dB below the FRF, %.1f dB above sigma_G\n', o, ...
        median(dbm(FRFs(:,o))-dbm(FRFs(:,o)-Gml(:,o))), median(dbm(FRFs(:,o)-Gml(:,o))-dbm(sG(:,o))));
end
xlabel('Frequency [Hz]')
    
