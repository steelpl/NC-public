function [fit,yMerged]=Example_seasonal()
% EXAMPLE_SEASONAL Two-product NC beta (unpublished).
% Training uses only two time series and their dates.
% Anomalies are merged in the units set by targetVariance.
old=rng;cleanup=onCleanup(@()rng(old)); %#ok<NASGU>
rng(7,'twister');
t=(datetime(2020,1,1):datetime(2024,12,31))';
phase=2*pi*(day(t,'dayofyear')-1)./day(datetime(year(t),12,31),'dayofyear');
signal=.06*sin(phase)+.018*randn(size(t));
X=[.24+signal+.015*randn(size(t)),.29+.8*signal+.022*randn(size(t))];
X(rand(size(X))<.08)=NaN;
train=t<datetime(2023,1,1);
Xtr=X(train,:);Xtest=X(~train,:);dates=t(train);
% Use the variance of A on common training dates as a transparent
% amplitude convention. No synthetic truth or validation data enters it.
rows=all(isfinite(Xtr),2); targetVariance=var(Xtr(rows,1));
[E,theta,~,info]=NC(Xtr,dates);
[N,a,~,fit]=SNRest(Xtr,dates,targetVariance);
assert(isequaln(E,fit.errorCov) && isequaln(theta,fit.theta));
assert(info.pair.usable && info.pair.seasonal.accepted);
fprintf('Two-product NC %s (%s)\n',info.pair.status,info.pair.publicationStatus);
fprintf('Mode: %s. Estimated B/A = %.4f, design = 0.8. Training days = %d.\n',...
    info.pair.method,info.pair.gainRatio,info.sample.nUsed);
disp(info.pair.seasonal);
u=SNRopt(N,a);
% NC already handled k. Apply native coefficients only to complete pairs.
yMerged=(Xtest-info.sample.trainingMean)*u;
assert(isequal(isfinite(yMerged),all(isfinite(Xtest),2)));
fprintf('%d complete evaluation dates. Output contains anomalies.\n',nnz(isfinite(yMerged)));
end
