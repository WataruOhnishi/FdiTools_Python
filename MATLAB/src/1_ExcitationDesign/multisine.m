function output = multisine(harm, Hampl, options)
%MULTISINE - Multisine Excitation Signal generation (MIMO).
%   ms = multisine(harmonics, Hamp, options)
%
% HARMONICS = parameter set concerning the excited harmonics
%   <>.fs      : Sampling frequency in Hz
%   <>.fl/.fh  : Lowest/Highest frequency lines
%   <>.df      : Spectral lines density
%   <>.fr      : Quasi-logarithmic freq ratio
% AMPLITUDE = vectors of transfer functions with input ampl spectrum
% OPTIONS = parameter set containing multisine design options
%   <>.itp     : Initial phase type - 's' schroeder / 'r' random
%   <>.ctp     : Compression type   - 'c' compressed / 'n' non-compressed
%   <>.gtp     : Grid spacing type  - 'l' linear / 'q' quasi-logarithmic
%   <>.dtp     : Density type       - 'f' full / 'o' odd / 'O' odd-odd
%                (odd: harmonics 2k+1, odd-odd: harmonics 4k+1 of df)
%   <>.seed    : (optional) seed of the random phases, itp = 'r'
%                omitted   : fixed seed, the same phases at every call
%                            (input i uses seed i-1; behaviour of v3.0)
%                integer s : input i uses seed s+i-1 (reproducible)
%                'shuffle' : new phases at every call, drawn from the global
%                            random stream (control it with RNG). Use this
%                            or different integers for the independent
%                            realizations of a BLA measurement.
%                The global random stream is never reseeded.
%   <>.Fa/.W/.H: (optional) extra arguments of the crest-factor compression
%                (ctp = 'c'), passed to msinl2p: snow harmonics Fa, weights
%                W and transfer function H (input-output compression)
% OUTPUT = time/frequency information of designed multisine signal
%   <>.x/time  : time domain data of multisine
%   <>.X/freq  : frequency domain data of multisine
%   <>.ex      : index of excited frequency lines
%   <>.cf      : Crest factor of the different signals
%   <>.harm    : Harmonics information
%   <>.Hampl   : Amplitude information
%   <>.options : Multisine parameter information
% Author       : Thomas Beauduin, KULeuven, PMA division, 2014
%              : Wataru Ohnishi, The University of Tokyo, 2019
%%%%%

% Calculation of signal parameters
nrofi = size(Hampl,2);                  % Number of inputs
nl = ceil(harm.fl/harm.df)+1;           % Lowest frequency number
nh = round(harm.fh/harm.df)+1;          % Highest frequency number
nrofs = ceil(harm.fs/harm.df);          % Number of time domain samples
if nrofi > 1, options.itp = 'r'; end    % MIMO experiments need r-phase

if mod(log2(nrofi),1)~=0, options.otp = 'o';  % Orthogonal multsines (general)
else                options.otp = 'e';  % Hadamard multisines (better cf)
end

% Calculation of Excited Harmonics
% (ex holds 1-based bin numbers: bin k+1 is harmonic k of df)
switch options.dtp
    case {'f','full'},    ex = (nl:1:nh);
    case {'o','odd'},     ex = (nl+mod(nl,2):2:nh);       % harmonics 2k+1
    case {'O','odd-odd'}, ex = (nl+mod(2-nl,4):4:nh);     % harmonics 4k+1
end
switch options.gtp
    case {'l','lin'}
    case {'q','qlog'},    ex = lin2qlog(ex,harm.fr);
end

% Optional settings
seed = []; Fa = []; Wc = 0; Hc = [];
if isfield(options,'seed'), seed = options.seed; end
if isfield(options,'Fa'),   Fa = options.Fa;     end
if isfield(options,'W'),    Wc = options.W;      end
if isfield(options,'H'),    Hc = options.H;      end

% Calculation of Optimized Spectrum
nR = max([nh; Fa(:)]);                  % snow harmonics may lie above fh
R = zeros(nrofi,nrofi,nR);
for i=1:nrofi %iは入力数
    w = 1i*2*pi*harm.df*(0:1:nrofs/2-1)';
    X = zeros(nh,1); w = w(1:nh);
    S = whos('Hampl');
    if strcmp(S.class,'frd')
        if strcmp(Hampl(i).FrequencyUnit,'Hz')
            Lia = ismembertol(harm.df*(0:1:nrofs/2-1)',Hampl(i).freq);
            Hampl2 = frd(zeros(size((0:1:nrofs/2-1)')),harm.df*(0:1:nrofs/2-1)','FrequencyUnit','Hz');
            Hampl2.resp(Lia) = Hampl(i).resp;
            Mag = abs(squeeze(Hampl2.resp));
        elseif strcmp(Hampl(i).FrequencyUnit,'rad/s')
            Lia = ismembertol(2*pi*harm.df*(0:1:nrofs/2-1)',Hampl(i).freq);
            Hampl2 = frd(zeros(size((0:1:nrofs/2-1)')),2*pi*harm.df*(0:1:nrofs/2-1)','FrequencyUnit','rad/s');
            Hampl2.resp(Lia) = Hampl(i).resp;
            Mag = abs(squeeze(Hampl2.resp));
        else, error('error in FrequencyUnit'); 
        end
    else
        if Hampl(i).Ts ~= 0                 % discrete-time amplitude filter
            Mag = abs(squeeze(freqresp(Hampl(i),imag(w))));
        else
            [Bn,An] = tfdata(Hampl(i),'v');
            Mag = abs(polyval(Bn,w)./polyval(An,w));
        end
    end
    X(ex) = Mag(ex);
    for j=1:nrofi %jは実験回数
        switch options.itp
            case {'r','random'}
                % the same phases for every experiment j of input i, so
                % that the experiments stay orthogonal
                if j == 1, Xr = randph(X,seed,i-1); end
                X = Xr;
            case {'s','schroed'}, X = schroed(X);
        end
        switch options.ctp
            %R.*Tより、i,jはp,qつまりiは入力, jはexp回数
            case {'n','non-comp'},   R(i,j,1:nh) = X;
            case {'c','compressed'}
                Xc = msinl2p(X,nrofs,options.itp,Fa,Wc,Hc);
                R(i,j,1:numel(Xc)) = Xc;
        end
    end
end

% Calculation of Orthogonal Transform
T = zeros(nrofi,nrofi,nR);
switch options.otp
    case {'e','even'}, T = hadamard(nrofi);
    case {'o','odd'},  T = orthogonal(nrofi);
end
T = repmat(T,[1,1,nR]);

% Calculation of Multisine Signal
S = zeros(nrofi,nrofi,nrofs);
S(:,:,(1:nR)) = R.*T;
s = 2*real(ifft(S,[],3));
rms = mean(abs(s.^2),3).^0.5;
x = s ./ repmat(rms, [1,1,nrofs]);
X = fft(x,[],3)/sqrt(nrofs);
X = X(:,:,1:floor(nrofs/2));
freq = harm.fs*(0:floor(nrofs/2)-1)'/nrofs;
time = (0:1/harm.fs:1/harm.df-1/harm.fs)';


% Calculation of Crest Factors
cf = zeros(nrofi,nrofi);
for i=1:nrofi
    for j=1:nrofi
        C = squeeze(S(i,j,:)); c = f2t(C,nrofs);
        cf(i,j) = lpnorm(c,inf)./effval(C,ex);
    end
end

% Ouput structure creation
output.x = x; output.time = time;
output.X = X; output.freq = freq;
output.ex = ex; output.cf = cf;

% Output setting information
output.harm = harm;
output.options = options;
output.Hampl = Hampl;
output.nrofs = length(squeeze(x));

end
