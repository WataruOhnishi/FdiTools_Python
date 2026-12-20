function [cost,interval,tag] = costtest(X,Y,freq,sX2,sY2,cXY,SYS,relax,nrofp)
% COSTTEST - Modelling residual cost validation test.
%   [cost,interval,tag] = costtest(X,Y,freq,sX2,sY2,cXY,SYS,relax,nrofp)
% X,Y,freq  : Input & output frequency domain data
% sX2,sY2   : per-component variance of X & Y (as returned by time2frf_ml)
% cXY       : per-component covariance between X & Y
% SYS       : Structure containing the estimated models
% relax     : 1 (default use): maximum-likelihood cost, the same value that
%             mlfdi prints, to be compared with INTERVAL.
%             otherwise: relaxed (BTLS) cost of fdicost, normalised; INTERVAL
%             does not apply to it.
% nrofp     : number of periods used for the sample (co)variances
% cost      : cost of every model (sorted, largest first) per transfer function
% interval  : 95% interval of the ML cost of a model without model errors,
%             E{V} = (M-1)/(M-2)*(F - ntheta/2), std{V} = sqrt of
%             (M-1)^3/((M-2)^2*(M-3))*(F - ntheta/2)   (M = nrofp, F lines per
%             transfer function, ntheta free parameters of the first model)
% Author    : Thomas Beauduin, KULeuven, PMA division, 2014
%%%%%
nrofi = size(X,2);                  % number of inputs
nrofo = size(Y,2);                  % number of outputs
nrofh = nrofi*nrofo;                % number of transfer functionss
nrofm = length(struct2cell(SYS));   % number of system models
nroff = length(freq(:));            % number of frequency lines

% Calculation of interval
model_c = struct2cell(SYS);
[Bn,An] = tfdata(model_c{1}(1,1),'v');
ntheta = (length(An)-1) + nnz(Bn);  % free parameters (monic denominator)
M = nrofp;
if M > 3
    Vnoise = ((M-1)/(M-2))*(nroff-ntheta/2);
    sVnoise = sqrt((M-1)^3/((M-2)^2*(M-3))*(nroff-ntheta/2));
else                                % exactly known (co)variances
    Vnoise = nroff-ntheta/2;
    sVnoise = sqrt(Vnoise);
end
interval = [Vnoise-2*sVnoise Vnoise+2*sVnoise];

% Calculation of residual cost
tag = cell(nrofm,nrofh);
cost = zeros(nrofm,nrofh);
for h=1:nrofh
    i = ceil(h/nrofo); o = h-(i-1)*nrofo;
    for m=1:nrofm
        [Bn,An] = tfdata(model_c{m}(o,i),'v');
        cost(m,h) = fdicost(Bn,An,freq,X(:,i),Y(:,o),...
                            sX2(:,i),sY2(:,o),cXY(:,h),relax,model_c{m}.Ts);
        % fdicost returns sum(|e|^2/s_e^2)/F for relax = 1; the ML cost of
        % mlfdi is sum(|e|^2/s_e^2)/2 with per-component variances.
        if relax == 1, cost(m,h) = cost(m,h)*nroff/2; end
    end
    tag(:,h) = fieldnames(SYS);
end
[~,index] = sort(sum(cost,2),'descend');
cost = cost(index,:);
tag = tag(index,:);

end

% Note:
% 1. this is for estimator selection
%    create additional function for model set/order selection
%    input: data + matrix of parameters + requirested estimator
