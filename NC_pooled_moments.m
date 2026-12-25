function [E,theta,rho2,info] = NC_pooled_moments(Q,L,n,minLinks)
% Input: positive definite sample covariance, lag autocovariances
% (one row per lag, two columns), and matching calendar link counts.
% info.lower and info.upper are joint matrix endpoints. Interpolate
% with a single fraction for all entries, never entry by entry.
if nargin<4, minLinks=30; end
validateattributes(Q,{'numeric'},{'real','finite','size',[2 2]})
validateattributes(L,{'numeric'},{'real','2d','ncols',2,'nonempty'})
validateattributes(n,{'numeric'},{'vector','finite','integer','nonnegative','numel',size(L,1)})
validateattributes(minLinks,{'numeric'},{'scalar','integer','finite','>=',2})
Q=double(Q); L=double(L); n=double(n(:));
if ~issymmetric(Q) || min(eig(Q))<=0
    error('NC:InvalidCovariance','Expected a symmetric positive definite Q.')
end
E=nan(2); theta=nan(2,1); rho2=theta;
use=n>=minLinks;
info=struct('status','insufficient-links','valid',false,'links',n,...
    'retained',use,'gain',NaN,'pooled',[NaN NaN],'signalRange',[NaN NaN],...
    'lower',E,'upper',E,'relativeDiameter',NaN,'relativeDiameterPSD',NaN);
if ~any(use), return; end
if any(any(~isfinite(L(use,:))))
    error('NC:InvalidLagMoments','Retained lag moments must be finite.')
end
g=(n(use)'/sum(n(use)))*L(use,:);
info.pooled=g;
if any(g<=0), info.status='nonpositive-pool'; return; end
k=sqrt(g(2))/sqrt(g(1)); u=[1;k];
% Q - s*u*u' is PSD exactly when s <= 1/(u'*(Q\u)).
hi=1/(u'*(Q\u)); lo=g(1);
if ~isfinite(k) || k<=0 || ~isfinite(hi) || hi<=0 || ~isfinite(k*k)
    error('NC:DynamicRange','Rescale the observations.')
end
info.gain=k;
info.signalRange=[lo hi];
scale=(1+k*k)/norm(Q,'fro');
info.relativeDiameterPSD=hi*scale;
if lo>hi, info.status='incompatible'; return; end
s=min(hi,max(lo,Q(1,2)/k));
theta=sqrt(s)*u;
E=Q-s*(u*u');
rho2=theta.^2./diag(Q);
info.lower=Q-hi*(u*u');
info.upper=Q-lo*(u*u');
info.relativeDiameter=(hi-lo)*scale;
info.valid=true;
info.status='ok';
end
