function [E,theta,rho2,info] = NC_pooled(X,dates,lags,minLinks)
% NC_POOLED  Two-product NC with a pooled IVd gain (unpublished beta).
% X has two columns. Use one row per observed day, with NaNs for gaps.
% The lag restriction assumes that errors contribute no autocovariance
% at selected lags and are orthogonal to the signal across those lags.
% Empty estimates (NaNs) are accompanied by info.status. No fallback.
if nargin<3, lags=[1 2 3 7]; end
if nargin<4, minLinks=30; end
validateattributes(X,{'numeric'},{'real','2d','ncols',2,'nonempty'})
validateattributes(lags,{'numeric'},{'vector','positive','finite','integer','nonempty'})
validateattributes(minLinks,{'numeric'},{'scalar','integer','finite','>=',2})
lags=double(lags(:));
if numel(unique(lags))~=numel(lags) || any(isinf(X(:)))
    error('NC:InvalidSeries','Use distinct lags and finite observations or NaN.')
end
if ~isdatetime(dates) || ~isvector(dates) || numel(dates)~=size(X,1) || any(isnat(dates(:)))
    error('NC:InvalidDates','Supply one valid datetime per row.')
end
[y,m,d]=ymd(dates(:));
day=days(datetime(y,m,d)-datetime(1970,1,1));
if any(diff(day)<=0), error('NC:InvalidDates','Days must strictly increase.'); end
keep=all(isfinite(X),2);
X=double(X(keep,:)); day=day(keep);
if numel(day)<2, error('NC:InsufficientData','Need at least two complete pairs.'); end
L=nan(numel(lags),2); n=zeros(size(lags));
for j=1:numel(lags)
    [~,a,b]=intersect(day,day+lags(j));
    n(j)=numel(a);
    if n(j)>=minLinks
        A=X(a,:); B=X(b,:);
        L(j,:)=sum((A-mean(A,1)).*(B-mean(B,1)),1)/(n(j)-1);
    end
end
[E,theta,rho2,info]=NC_pooled_moments(cov(X),L,n,minLinks);
info.lags=lags;
info.nUsed=numel(day);
end
