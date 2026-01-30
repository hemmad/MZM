function H = trans_func(filter,f) %#codegen
%% TRANS_FUNC
% This function creates the transfer function of a given filter
% H = trans_func(filter,f)
%
%   *** INPUT VARIABLES ***
%  filter:       filter parameters (shape, order, bandwidth, ... )
%  f:            frequency vector (same normalization as bandwidth)
%

%% Supergaussian filter
%  filter.bw:  low-pass 3dB-bandwidth
%  filter.ord: supergaussian order (1: Gaussian)
%
if strcmp(filter.shape,'G')
    fn=f/filter.bw;         % normalized frequency vector
    H=exp(-0.5*log(2)*((fn).^(2*filter.ord)));

%% Raised-cosine (RC) filter
%  filter.rate:  symbol rate (1/T, for Nyquist condition)
%  filter.roff: roll-off factor
%
elseif strcmp(filter.shape,'RC')
    fn=f/filter.rate;       % normalized frequency vector
    ro=filter.roff;         % roll-off factor
    H=ones(size(fn));
    ind=find((abs(fn)>0.5*(1-ro))&(abs(fn)<0.5*(1+ro)));
    H(ind)=0.5*(1+cos(pi/ro*(abs(fn(ind))-0.5*(1-ro))));
    H(abs(fn)>=0.5*(1+ro))=0;

%% Root-raised-cosine (RRC) filter
%  filter.rate:  symbol rate (1/T, for Nyquist condition)
%  filter.roff: roll-off factor
%
elseif strcmp(filter.shape,'RRC')
    fn=f/filter.rate;       % normalized frequency vector 
    ro=filter.roff;         % roll-off factor
    H=ones(size(fn));
    ind=find((abs(fn)>0.5*(1-ro))&(abs(fn)<0.5*(1+ro)));
    H(ind)=sqrt(0.5*(1+cos(pi/ro*(abs(fn(ind))-0.5*(1-ro)))));
    H(abs(fn)>=0.5*(1+ro))=0;
    
%% Wave-selective switch (WSS) filter, finisar paper
%
elseif strcmp(filter.shape,'WSS')
    sgr2 = filter.BWotf/(2*sqrt(log(2)));
    B2 = 0.5*filter.B;
    %H=0.5*sgr2*sqrt(pi)*(erf((B2-f)/sgr2)-erf((-B2-f)/sgr2));
    H=0.5*(erf((B2-f)/sgr2)-erf((-B2-f)/sgr2));

%% Non-return-to-zero (NRZ) pulse, with RC shape in time
%  filter.rate:  symbol rate
%  filter.roff: roll-off factor
%
elseif strcmp(filter.shape,'NRZ')
    fn=f/filter.rate;       % normalized frequency vector
    ro=filter.roff;         % roll-off factor
    den=1-(2*ro*fn).^2;
    ind= abs(den)<1e-12; % Use a small tolerance for floating point
    fn_no_zero = fn;
    fn_no_zero(fn==0) = 1e-12; % Avoid division by zero at DC
    H=sin(pi*fn_no_zero)./(pi*fn_no_zero).*cos(pi*ro*fn_no_zero)./den;
    H(fn==0)=1;
    H(ind)=pi/4 * sinc(1/(2*ro)); % Correct value at the singularity
elseif strcmp(filter.shape,'NRZG')
    %filtro NRZ
    fn=f/filter.rate;       % normalized frequency vector
    ro=filter.roff;         % roll-off factor
    den=1-(2*ro*fn).^2;
    ind= abs(den)<1e-12;
    fn_no_zero = fn;
    fn_no_zero(fn==0) = 1e-12;
    H=sin(pi*fn_no_zero)./(pi*fn_no_zero).*cos(pi*ro*fn_no_zero)./den;
    H(fn==0)=1;
    H(ind)=pi/4 * sinc(1/(2*ro));
    %filtro gaussiano in cascata
    H=H.*exp(-0.5*log(2)*((fn.*filter.rate./filter.bw).^(2*filter.ord)));   
else
    H=zeros(size(f));
end