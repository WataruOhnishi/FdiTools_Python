function X = randph(X,seed,offset) 
%RANDPH - random multisine phase design [-pi,pi]
%   X = randph(X,seed,offset)
% X (in)   : ampl. spectrum of signals column by column
% seed     : []        -> fixed seed OFFSET (same phases at every call)
%            integer   -> seed SEED+OFFSET (reproducible)
%            'shuffle' -> phases drawn from the global random stream
% offset   : seed offset (input number - 1), default 0
% X (out)  : spectrum with random phases 
% The global random stream is not reseeded (a private stream is used).
% Author   : Thomas Beauduin, KULeuven, 2014
%%%%%
if nargin < 2, seed = []; end
if nargin < 3, offset = 0; end
ampl = abs(X);
if ischar(seed) || isstring(seed)
    if ~strcmpi(seed,'shuffle')
        error('randph:seed','seed must be an integer, [] or ''shuffle''.');
    end
    u = rand(size(ampl));               % global stream
else
    if isempty(seed), seed = 0; end
    % same numbers as rng(seed+offset); rand(...), without touching the
    % global stream
    st = RandStream('mt19937ar','Seed',seed+offset);
    u = rand(st,size(ampl));
end
phase = (2*u-1)*pi; 
X = ampl.*exp(1i*phase); 
 
end
