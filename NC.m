function [EeeT_est, theta_est, rho2_est, info] = NC(covx, opts, seriesOptions)
% ============================================================
% N-Tuple Collocation (NC)
% N >= 3: published NC method, unchanged v1.1.0 covariance solver.
% N = 2: NC v2 beta (unpublished). The cited NC paper does not describe
% this constrained two-product estimator. See README.md for assumptions.
% Constrained rank-1 decomposition of a covariance matrix
%
% NC(X,dates[,opts]) fits products in columns using the common finite
% training rows. dates is a strictly increasing daily datetime
% vector, with gaps allowed. Supply screened physical observations.
% Two-product NC is BETA and unpublished. NC(X,dates) pools lagged
% autocovariances using opts.lags (default [1 2 3 7] days) and opts.minLinks
% (default 30 per lag). It assumes a shared stationary signal, a constant
% positive response ratio and negligible error autocovariance and signal-error
% cross terms at retained lags. No viable pool or incompatible bounds give
% NaN estimates. Check info.valid, info.status and info.pair.usable.
% info.lower and info.upper are joint endpoints, not confidence limits.
% For precomputed moments use NC(Q,struct('lagCov',L,'links',n)), where
% L has two columns, one row per lag, and n counts matched pairs per row.
% An explicit pairGainRatio selects a fixed-gain fit without lag restrictions.
% Do not apply the fitted scale twice. All outputs use native coordinates.
% For N>=3 this call runs NC(cov(Xcomplete),opts) without pair constraints.
% NC(Q[,opts]) remains the covariance-only interface. Q contains no dates.
%
% INPUT
%   covx : p-by-p covariance matrix Q or training observations X when
%          the second input is a datetime vector (pass options third)
%   opts : optional structure controlling numerical optimization
%          opts.nStarts       : number of deterministic spectral starts
%          opts.nRandomStarts : number of additional random starts
%          opts.randomSeed    : random seed for random starts
%          opts.maxIters      : maximum iterations per start
%          opts.patience      : early-stopping patience
%          opts.enforcePSD    : enforce PSD error covariance, default true
%                              false is a raw diagnostic comparison only
%          opts.repairInputPSD: repair indefinite input covariance, default true
%          opts.pairGainRatio: N=2 only, native theta(2)/theta(1) > 0
%                              explicit override. Reverse via 1/k.
%                              A scale change Xj -> cj*Xj needs k -> c2/c1*k.
%          opts.pairFallback: 'error' rejects implicit k=1 for Q alone.
%          opts.verbose       : print optimization summary
%
% OUTPUT
%   EeeT_est  : estimated error covariance (p-by-p), symmetric
%   theta_est : estimated latent-scaling vector (p-by-1)
%   rho2_est  : squared correlation with latent signal (p-by-1)
%   info      : diagnostic structure with objective and convergence details
%
% Revised estimator for the three-merging-method comparison. Returned estimates
% use an admissible exact solution for three products. Other fits use
% dimensionless off-diagonal L1 loss; feasible residual candidates are
% compared after PSD projection. For four or more products this is a
% multistart numerical estimate, without a global optimality certificate.
% info.objective retains the original covariance-unit residual for callers.
% info.standardizedObjective and info.relativeResidual describe the fitted
% dimensionless loss. FitClass is exact/bound/sign for nonzero triples,
% degenerate for triples with zero covariances, multi for larger inputs,
% and pair-constrained for two products. Polarities are anchored to the
% first non-negligible standardized loading.
% The N=2 covariance alone remains underdetermined (info.p2Underdetermined).
% The extra equality gives a conditional fit. Physical identification
% remains uncertain. Check info.pair.usable, reason, noSignal and atPSDLimit.
% For pooled fits, inspect info.links, info.retained and info.signalRange.
%
% REFERENCES
%   Kim, S., Sharma, A., Liu, Y. Y., & Young, S. I. (2022).
%     Rethinking Satellite Data Merging: From Averaging to SNR Optimization.
%     IEEE Transactions on Geoscience and Remote Sensing, 60, 1–15.
%     https://doi.org/10.1109/TGRS.2021.3107028
%
%   Pham, H. T., & Kim, S. (2027).
%     N-Tuple Collocation for Reference-Free Uncertainty Estimation from
%     Multi-Source Hydrological Data: Beyond Triple Collocation and
%     Three-Cornered Hat.
%     Journal of Hydrology, 682, 136749.
%     https://doi.org/10.1016/j.jhydrol.2026.136749
%
% Cite the published methods as appropriate. For the N=2 beta, also
% record the software revision and report the response assumption.
% ============================================================

%% ---------- Input validation ----------
if nargin < 1
    error('NC requires one input argument: covx');
end
if nargin>=2 && isdatetime(opts)
    if nargin<3 || isempty(seriesOptions), seriesOptions=struct(); end
    [EeeT_est,theta_est,rho2_est,info]=fit_dated(covx,opts,seriesOptions);
    return
elseif nargin>2
    error('NC:InvalidDates','For NC(X,dates,opts), dates must be a datetime vector.');
end

if nargin < 2 || isempty(opts)
    opts = struct();
end

if ~isnumeric(covx) || ~isreal(covx) || ~ismatrix(covx) || ...
        size(covx,1) ~= size(covx,2) || size(covx,1) < 2
    error('NC:InvalidCovariance', 'Input covx must be a real square matrix with p >= 2.');
end

if any(~isfinite(covx(:)))
    error('Input covx must contain only finite values.');
end

p = size(covx,1);
if ~isstruct(opts) || ~isscalar(opts)
    error('NC:InvalidOptions', 'opts must be a scalar structure.');
end

if isfield(opts,'lagCov') || isfield(opts,'links')
    if ~all(isfield(opts,{'lagCov','links'})) || ~isempty(setdiff(fieldnames(opts),{'lagCov','links','minLinks'}))
        error('NC:InvalidOptions','Supply lagCov and links together, optionally with minLinks.')
    end
    [EeeT_est,theta_est,rho2_est,info]=pooled_moments(covx,opts.lagCov,opts.links,getOpt(opts,'minLinks',30));
    return
end
if isfield(opts,'lags') || isfield(opts,'minLinks')
    error('NC:InvalidOptions','Use dates or supply both lagCov and links.')
end
%% ---------- Parameters ----------
params.betaFactor    = getOpt(opts, 'betaFactor', 0.5);
% Half the former default step because the exact symmetric gradient is 2*S*theta.
params.eta0          = getOpt(opts, 'eta0', 0.005);
params.maxIters      = getOpt(opts, 'maxIters', 2000);
params.minIters      = getOpt(opts, 'minIters', 20);
params.patience      = getOpt(opts, 'patience', 30);
params.tol           = getOpt(opts, 'tol', 1e-12);
params.objTol        = getOpt(opts, 'objTol', 1e-10);
params.etaDecay      = getOpt(opts, 'etaDecay', 0.7);
params.etaMin        = getOpt(opts, 'etaMin', 1e-10);
params.lineSearchMax = getOpt(opts, 'lineSearchMax', 12);
params.nStarts       = min(p, max(1, getOpt(opts, 'nStarts', min(4, p))));
params.nRandomStarts = max(0, getOpt(opts, 'nRandomStarts', 0));
params.randomSeed    = getOpt(opts, 'randomSeed', 1);
params.enforcePSD    = getOpt(opts, 'enforcePSD', true);
params.repairInputPSD = getOpt(opts, 'repairInputPSD', true);
params.psdTol        = getOpt(opts, 'psdTol', 1e-10);
params.verbose       = getOpt(opts, 'verbose', false);
validate_parameters(params);

%% Work in dimensionless product units.
Qoriginal = 0.5*double(covx) + 0.5*double(covx');
covarianceScale=max(abs(Qoriginal(:)));
if covarianceScale==0, covarianceScale=1; end
Qbase=Qoriginal;
inputRepaired=false;
% An invalid covariance can contain a non-positive variance with nonzero
% cross terms. Retain the original opt-in repair behavior for these inputs.
zeroVar=diag(Qbase)<=0;
if any(diag(Qbase)<0) || any(any(Qbase(zeroVar,:)~=0))
    [Qbase,initial]=repair_psd_matrix(Qbase,params.psdTol,params.repairInputPSD,'Input covariance matrix');
    inputRepaired=initial.repaired;
end
scale=sqrt(max(0,diag(Qbase)));
divisor=scale; divisor(divisor==0)=1;
R=(Qbase./divisor)./divisor';
[R,check]=repair_psd_matrix(R,params.psdTol,params.repairInputPSD,'Input product correlation matrix');
inputRepaired=inputRepaired||check.repaired;
Q=(R.*divisor).*divisor';
diagR=max(0,diag(R));
bounds=sqrt(diagR);
offMask=~eye(p);
beta=min(params.betaFactor*min(diagR),0.95*max(eig(R)));
fitClass='multi'; exact=false;
tri=[];
if p==3
    qr=[R(1,2);R(1,3);R(2,3)];
    if any(qr==0)
        fitClass='degenerate';
    elseif prod(sign(qr))<0
        fitClass='sign';
    else
        sq=[qr(1)*(qr(2)/qr(3)); qr(1)*(qr(3)/qr(2)); qr(2)*(qr(3)/qr(1))];
        tri=sqrt(sq).*[1;sign(qr(1));sign(qr(2))];
        exact=all(sq<=diagR+16*eps(max(1,max(diagR))));
        if exact, fitClass='exact'; else, fitClass='bound'; end
    end
end
% Keep the objective and the PSD map in the same dimensionless units. The
% rounded correlation is only used to generate search candidates for p>=4.
% Selection and all reported diagnostics use the original correlation.
if p==2
    [u,raw,psdInfo,pairInfo]=solve_pair(R,divisor,opts,params);
    fitClass='pair-constrained';
    bestStart=1;
    startInfo=struct('initialObjective',offdiag_L1_objective(R,raw,offMask), ...
        'finalObjective',offdiag_L1_objective(R,u,offMask),'iterations',0,'converged',true);
elseif exact
    u=min(max(tri,-bounds),bounds);
    raw=u;
    bestStart=1;
    startInfo=struct('initialObjective',0,'finalObjective',offdiag_L1_objective(R,u,offMask),'iterations',0,'converged',true);
    psdInfo=no_repair();
else
    searchR=R;
    if p>=4
        searchR=round(R,13);
    end
    anchor=R./max(bounds',realmin);
    if p==3 && ~any(diagR==0) && ~strcmp(fitClass,'degenerate')
        % For a three-product, nonzero, inadmissible system, a unit-bound
        % anchor can attain the global box-L1 minimum. Each such candidate
        % has a PSD residual (the corresponding Schur complement). A
        % bound violation leaves one underestimated edge; a sign conflict
        % must mismatch at least one edge. Changing either matched edge by
        % |d| changes their product by at most |d|. Evaluate all three.
        candidates=anchor;
    else
        spectral=build_theta_starts(searchR,beta,bounds,params);
        candidates=[anchor,spectral];
        for j=1:size(spectral,2)
            legacy=run_projected_l1(searchR,spectral(:,j),bounds,offMask,params);
            candidates(:,end+1)=legacy; %#ok<AGROW>
        end
    end
    if ~isempty(tri), candidates(:,end+1)=project_theta(tri,bounds); end
    count=size(candidates,2);
    startInfo=repmat(struct('initialObjective',0,'finalObjective',0,'iterations',0,'converged',true),count,1);
    best=inf; bestStart=1;
    for j=1:count
        candidate=candidates(:,j);
        initialObj=offdiag_L1_objective(R,candidate,offMask);
        if p>=4 || strcmp(fitClass,'degenerate')
            [trial,it]=coordinate_medians(searchR,candidate,bounds,params);
            proposals=[candidate,trial];
        else
            it=0;
            proposals=candidate;
        end
        finalObj=Inf;
        for k=1:size(proposals,2)
            rawTrial=proposals(:,k); uTrial=rawTrial; map=no_repair();
            if params.enforcePSD && min(eig(R-uTrial*uTrial')) < -16*p*eps(max(1,norm(R,'fro')))
                [uTrial,map]=enforce_residual_psd(R,uTrial,params.psdTol);
            end
            obj=offdiag_L1_objective(R,uTrial,offMask);
            finalObj=min(finalObj,obj);
            if obj < best-32*p*eps(max(1,obj)) || isinf(best)
                best=obj; u=uTrial; raw=rawTrial; psdInfo=map; bestStart=j;
            end
        end
        startInfo(j)=struct('initialObjective',initialObj,'finalObjective',finalObj,'iterations',it,'converged',it<params.maxIters);
    end
end
% The overall sign is arbitrary. Anchor to the first non-negligible
% standardized loading so multiplying a product by 100 cannot flip the score.
anchor=find(abs(u)>32*eps*max(abs(u)),1);
if ~isempty(anchor) && u(anchor)<0, u=-u; raw=-raw; end
theta_est=divisor.*u;
EeeT_est=Q-theta_est*theta_est';
EeeT_est=(EeeT_est+EeeT_est')/2;
rho2_est=nan(p,1); positive=diagR>0;
rho2_est(positive)=min(1,max(0,u(positive).^2./diagR(positive)));
offTotal=sum(abs(R(offMask)));
rawTotal=sum(abs(Q(offMask)));
rawObj=offdiag_L1_objective(Q,theta_est,offMask);
rawBefore=offdiag_L1_objective(Q,divisor.*raw,offMask);
stdObj=offdiag_L1_objective(R,u,offMask);
residual=R-u*u';
info=struct();
info.FitClass=fitClass;
info.standardizedObjective=stdObj;
info.standardizedObjectiveBeforePSD=offdiag_L1_objective(R,raw,offMask);
info.relativeResidual=stdObj/max(realmin,offTotal);
info.rawRelativeResidual=rawObj/max(realmin,rawTotal);
info.boundActive=positive & abs(abs(raw)-bounds)<=1e-8.*bounds;
info.boundActiveAfterPSD=positive & abs(abs(u)-bounds)<=1e-8.*bounds;
info.negativeLoading=u < -1e-10*max(abs(u));
weight=pinv(R)*u;
info.negativeWeight=weight < -1e-10*max(abs(weight));
info.objective=rawObj;
info.objectiveBeforePSD=rawBefore;
info.objectiveChangePSD=rawObj-rawBefore;
info.objectiveChangePSDRelativeToQ=(rawObj-rawBefore)/max(norm(Q,'fro'),realmin);
info.bestStart=bestStart;
info.nStarts=numel(startInfo);
info.startInfo=startInfo; % start objectives are now in correlation units.
info.minErrorVariance=min(diag(EeeT_est));
info.minErrorCovEigenvalue=min(eig(EeeT_est));
info.maxRho2=max(rho2_est);
info.feasibleDiagonal=all(diag(residual)>=-params.psdTol);
info.feasiblePSD=min(eig(residual))>=-params.psdTol*max(norm(R,'fro'),realmin);
info.inputMinEigenvalue=min(eig(Qoriginal));
info.inputPSDRepaired=inputRepaired;
info.inputPSDRelativeChange=norm(Q-Qoriginal,'fro')/max(norm(Qoriginal,'fro'),realmin);
info.psdEnforced=params.enforcePSD;
info.psdRepairApplied=psdInfo.applied;
info.thetaScalePSD=psdInfo.thetaScale;
info.thetaRelativeChangePSD=psdInfo.thetaRelativeChange;
info.rangeProjectionRelativeChange=psdInfo.rangeProjectionRelativeChange;
info.mahalanobisSquaredBeforeShrink=psdInfo.mahalanobisSquaredBeforeShrink;
info.decompositionRelativeError=norm(Q-theta_est*theta_est'-EeeT_est,'fro')/max(norm(Q,'fro'),realmin);
info.covarianceScale=covarianceScale;
info.requestedSpectralShift=params.betaFactor*min(diagR);
info.actualSpectralShift=beta;
info.spectralShiftAdapted=beta~=info.requestedSpectralShift;
info.p2Underdetermined=p==2;
info.physicalErrorIdentified=false;
info.estimator='Exact three-product fit or dimensionless off-diagonal L1 fit';
if p==2
    info.pair=pairInfo;
    info.pair.status='beta';
    info.pair.publicationStatus='unpublished';
    info.pair.usable=~info.pair.noSignal && info.feasiblePSD && info.feasibleDiagonal;
    info.pair.method='supplied';
    info.pair.fallback=pairInfo.assumedEqualResponse;
    if info.pair.fallback, info.pair.method='equal-covariance-only'; end
    info.estimator='Two-product off-diagonal L1 with native response ratio';
    params.pairGainRatio=pairInfo.gainRatio;
end
info.params=params;
if params.verbose
    fprintf('NC: %s, correlation-unit relative residual %.5g, minimum error eigenvalue %.5g\n',fitClass,info.relativeResidual,info.minErrorCovEigenvalue);
end
end

function policy=pair_policy(opts)
policy=getOpt(opts,'pairFallback','equal');
if isstring(policy) && isscalar(policy),policy=char(policy);end
if ~ischar(policy) || ~isrow(policy) || ~any(strcmp(policy,{'equal','error'}))
    error('NC:InvalidFallback','pairFallback must be ''equal'' or ''error''.');
end
end

function [E,t,r,info]=fit_dated(X,dates,opt)
% Estimate only on complete collocations. Preserve the original calendar.
if ~isstruct(opt) || ~isscalar(opt)
    error('NC:InvalidOptions','Options must be a scalar structure.');
end
if ~isnumeric(X) || ~isreal(X) || ~ismatrix(X) || size(X,2)<2 || any(isinf(X(:)))
    error('NC:InvalidSeries','Expected a real training matrix with >=2 columns, finite or NaN.');
end
if ~isvector(dates) || numel(dates)~=size(X,1) || any(isnat(dates(:)))
    error('NC:InvalidDates','Use one valid datetime per observation row.');
end
dates=dates(:);
if ~issorted(dateshift(dates,'start','day'),'strictascend')
    error('NC:InvalidDates','Dates must be increasing, with at most one observation per calendar day.');
end
keep=all(isfinite(X),2);
if nnz(keep)<2
    error('NC:InsufficientData','The covariance requires at least two jointly valid rows.');
end
X=double(X(keep,:)); dates=dates(keep);
Q=cov(X);
pair=size(X,2)==2;
auto=pair && (~isfield(opt,'pairGainRatio') || isempty(opt.pairGainRatio));
if auto
    if ~isempty(setdiff(fieldnames(opt),{'lags','minLinks','pairFallback'}))
        error('NC:InvalidOptions','Automatic two-product fits accept lags and minLinks.')
    end
    [E,t,r,info]=pooled_series(X,dates,getOpt(opt,'lags',[1 2 3 7]),getOpt(opt,'minLinks',30));
else
    [E,t,r,info]=NC(Q,opt);
end
info.sample=struct('nInput',numel(keep),'nUsed',nnz(keep),'nMissing',nnz(~keep),...
    'firstDate',dates(1),'lastDate',dates(end),'trainingMean',mean(X,1));
end

function [E,theta,rho2,info]=pooled_series(X,dates,lags,minLinks)
validateattributes(lags,{'numeric'},{'vector','positive','finite','integer','nonempty'})
validateattributes(minLinks,{'numeric'},{'scalar','integer','finite','>=',2})
lags=double(lags(:));
if numel(unique(lags))~=numel(lags) || any(isinf(X(:)))
    error('NC:InvalidSeries','Use distinct lags and finite observations or NaN.')
end
[y,m,d]=ymd(dates(:));
day=days(datetime(y,m,d)-datetime(1970,1,1));
if any(diff(day)<=0), error('NC:InvalidDates','Days must strictly increase.'); end
L=nan(numel(lags),2); n=zeros(size(lags));
for j=1:numel(lags)
    [~,a,b]=intersect(day,day+lags(j));
    n(j)=numel(a);
    if n(j)>=minLinks
        A=X(a,:); B=X(b,:);
        L(j,:)=sum((A-mean(A,1)).*(B-mean(B,1)),1)/(n(j)-1);
    end
end
[E,theta,rho2,info]=pooled_moments(cov(X),L,n,minLinks);
info.lags=lags;
info.nUsed=numel(day);
end

function [E,theta,rho2,info] = pooled_moments(Q,L,n,minLinks)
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
info.pair=struct('status','beta','publicationStatus','unpublished','method','pooled-IVd',...
    'fallback',false,'assumedEqualResponse',false,'usable',false,'gainRatio',NaN);
info.p2Underdetermined=true;
info.physicalErrorIdentified=false;
info.FitClass='pair-constrained';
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
info.gain=k; info.pair.gainRatio=k;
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
info.valid=true; info.pair.usable=true;
info.status='ok';
end

function [u,raw,map,z]=solve_pair(R,divisor,opts,params)
% Native loadings theta = sqrt(s)*[1;k]. For two products the v1 loss
% is 2*abs(Q12-k*s)/(divisor(1)*divisor(2)), monotone either side of
% Q12/k. Intersect this ray with the diagonal box and (normally) PSD cone.
% Use the equivalent dimensionless problem to avoid cancellation and to
% preserve unit changes when the supplied gain ratio is transformed too.
implicit=~isfield(opts,'pairGainRatio') || isempty(opts.pairGainRatio);
if implicit
    if strcmp(pair_policy(opts),'error')
        error('NC:DatesRequired','A pair covariance alone has no lag information. Supply NC(X,dates) or a justified pairGainRatio.');
    end
    warning('NC:AssumedEqualResponse', ...
        ['Covariance-only pair, no lag information available. Assuming k=1. ', ...
         'Use NC(X,dates) for the pooled IVd method or supply opts.pairGainRatio.']);
end
k=getOpt(opts,'pairGainRatio',1);
if ~isnumeric(k) || ~isreal(k) || ~isscalar(k) || ~isfinite(k) || k<=0
    error('NC:InvalidPairGainRatio','pairGainRatio must be a positive finite real scalar.');
end
k=double(k);
b=sqrt(max(0,diag(R)));
sd=divisor.*b;
raw=zeros(2,1); u=raw; map=no_repair();
z=struct('gainRatio',k,'assumedEqualResponse',implicit, ...
    'reason','zero-variance','atPSDLimit',false,'noSignal',true, ...
    'psdSignalMax',0,'fittedSignalVariance',0,'uniqueGivenConstraint',true);
if any(sd==0)
    % If either variance vanishes, both positive-ratio loadings must vanish.
    return
end
% h is proportional to [1/sd(1); k/sd(2)], with max(h)=1.
a=[sd(2); k*sd(1)];
if all(isfinite(a)) && all(a>0)
    h=a/max(a);
else
    q=[log(sd(2)); log(k)+log(sd(1))];
    h=exp(q-max(q));
end
if min(h)<realmin
    error('NC:PairDynamicRange','Rescale inputs and pairGainRatio to a representable range.');
end
r=max(-1,min(1,R(1,2)/(b(1)*b(2))));
p12=h(1)*h(2);
% u = sqrt(t)*(b.*h). The diagonal box is 0 <= t <= 1.
% det(corr - t*h*h') = (1-r)*(1+r) - t*d.
% The sum-of-squares form avoids subtracting nearly identical numbers.
d=(h(1)-h(2))^2+2*(1-r)*p12;
if r==1 && abs(h(1)-h(2))<=8*eps
    cap=1; % rank one aligned with the gain vector
elseif r==1 || r==-1
    cap=0; % no positive common signal on this ray
else
    cap=min(1,max(0,(1-r)*(1+r)/d));
end
tBox=min(1,max(0,r/p12));
t=tBox;
if params.enforcePSD
    t=min(tBox,cap);
end
raw=sqrt(tBox)*(b.*h);
u=sqrt(t)*(b.*h);
z.psdSignalMax=cap*(sd(1)*h(1))^2;
z.fittedSignalVariance=(divisor(1)*u(1))^2;
z.noSignal=t==0;
z.atPSDLimit=params.enforcePSD && abs(t-cap)<=32*eps(max(t,cap));
if r<=0
    z.reason='nonpositive-covariance';
elseif cap==0 && params.enforcePSD
    z.reason='incompatible-rank-one';
elseif r>p12*cap+32*eps && params.enforcePSD
    z.reason='psd-bound';
elseif r>p12+32*eps
    z.reason='diagonal-bound';
else
    z.reason='zero-offdiagonal';
end
if cap>0
    map.mahalanobisSquaredBeforeShrink=tBox/cap;
elseif tBox>0
    map.mahalanobisSquaredBeforeShrink=Inf;
end
if t<tBox
    map.thetaScale=sqrt(t/tBox);
    map.thetaRelativeChange=1-map.thetaScale;
    map.applied=true;
end
end

function result=no_repair()
result=struct('applied',false,'thetaScale',1,'rangeProjectionRelativeChange',0,'thetaRelativeChange',0,'mahalanobisSquaredBeforeShrink',NaN);
end

function [u,iter]=coordinate_medians(R,u,bounds,params)
% A coordinatewise minimum is the weighted median of R_ij/u_j with weights
% |u_j|. Choose the projection of the current value into a tied interval.
p=length(u);
for iter=1:params.maxIters
    last=u;
    for i=1:p
        keep=u~=0; keep(i)=false;
        if ~any(keep), continue; end
        [values,order]=sort(R(keep,i)./u(keep));
        weights=abs(u(keep)); cumulative=cumsum(weights(order)); half=cumulative(end)/2;
        tol=16*eps(cumulative(end));
        left=find(cumulative>=half-tol,1);
        right=find(cumulative>=half+tol,1);
        if isempty(right),right=numel(values);end
        u(i)=max(-bounds(i),min(bounds(i),max(values(left),min(values(right),u(i)))));
    end
    if norm(u-last,Inf)<=max(32*eps,params.tol), break; end
end
end

%% ============================================================
% Local function 0: Option reader
%% ============================================================
function value = getOpt(opts,name,defaultValue)

if isfield(opts,name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end

end


function validate_parameters(params)
nonnegative = {'betaFactor','tol','objTol','psdTol'};
positive = {'eta0','etaMin'};
integers = {'maxIters','minIters','patience','lineSearchMax','nStarts','nRandomStarts','randomSeed'};
for i = 1:numel(nonnegative)
    validateattributes(params.(nonnegative{i}), {'numeric'}, ...
        {'real','scalar','finite','nonnegative'}, 'NC', nonnegative{i});
end
for i = 1:numel(positive)
    validateattributes(params.(positive{i}), {'numeric'}, ...
        {'real','scalar','finite','positive'}, 'NC', positive{i});
end
for i = 1:numel(integers)
    validateattributes(params.(integers{i}), {'numeric'}, ...
        {'real','scalar','finite','integer','nonnegative'}, 'NC', integers{i});
end
if params.maxIters < 1 || params.lineSearchMax < 1 || params.nStarts < 1
    error('NC:InvalidOptions', 'maxIters, lineSearchMax, and nStarts must be positive.');
end
validateattributes(params.etaDecay, {'numeric'}, {'real','scalar','finite','>',0,'<',1}, 'NC','etaDecay');
validateattributes(params.enforcePSD, {'logical','numeric'}, {'scalar','binary'}, 'NC','enforcePSD');
validateattributes(params.repairInputPSD, {'logical','numeric'}, {'scalar','binary'}, 'NC','repairInputPSD');
end


%% ============================================================
% Local function 1: Initializations
%% ============================================================
function thetaStarts = build_theta_starts(Q,beta,sqrtDiagQ,params)

p = size(Q,1);

[vecs, vals] = eig(Q - beta * eye(p));
eigVals = diag(vals);
[eigVals, order] = sort(eigVals, 'descend');
vecs = vecs(:,order);

nSpectral = min(params.nStarts, p);
thetaStarts = zeros(p, nSpectral + params.nRandomStarts);

for i = 1:nSpectral
    theta = sqrt(max(eigVals(i),0)) * vecs(:,i);
    thetaStarts(:,i) = project_theta(theta,sqrtDiagQ);
end

if params.nRandomStarts > 0
    stream = RandStream('mt19937ar','Seed',params.randomSeed);
    for i = 1:params.nRandomStarts
        idx = nSpectral + i;
        theta = sqrtDiagQ .* (2*rand(stream,p,1) - 1);
        thetaStarts(:,idx) = project_theta(theta,sqrtDiagQ);
    end
end

% Remove duplicate zero starts except when every initialization is zero.
norms = vecnorm(thetaStarts);
if any(norms > 0)
    thetaStarts = thetaStarts(:, norms > 0);
end

end


%% ============================================================
% Local function 2: Projected L1 optimization
%% ============================================================
function [bestTheta,bestObj,info] = run_projected_l1(Q,theta0,sqrtDiagQ,offMask,params)

theta = project_theta(theta0,sqrtDiagQ);
obj_prev = offdiag_L1_objective(Q,theta,offMask);

bestTheta = theta;
bestObj = obj_prev;

eta = params.eta0 / max(norm(theta),1e-8);
noImprove = 0;
converged = false;

for k = 1:params.maxIters

    theta_outer = theta * theta';

    % Exact subgradient of sum_{i~=j}|Q_ij - theta_i*theta_j|.
    % Both (i,j) and (j,i) occur in the symmetric sum.
    S = sign(theta_outer - Q);
    S(~offMask) = 0;
    grad = 2 * S * theta;

    accepted = false;
    etaTry = eta;

    for j = 1:params.lineSearchMax
        theta_new = theta - etaTry * grad;
        theta_new = project_theta(theta_new,sqrtDiagQ);
        obj_new = offdiag_L1_objective(Q,theta_new,offMask);

        if obj_new <= obj_prev
            accepted = true;
            break;
        end

        etaTry = max(etaTry * params.etaDecay, params.etaMin);
    end

    if ~accepted
        obj_new = obj_prev;
        theta_new = theta;
    end

    eta = etaTry;

    if obj_new < bestObj - params.objTol * max(1,bestObj)
        bestObj = obj_new;
        bestTheta = theta_new;
        noImprove = 0;
    else
        noImprove = noImprove + 1;
    end

    if k >= params.minIters && noImprove >= params.patience
        converged = true;
        break;
    end

    theta = theta_new;
    obj_prev = obj_new;
end

info = struct();
info.initialObjective = offdiag_L1_objective(Q,theta0,offMask);
info.finalObjective = bestObj;
info.iterations = k;
info.converged = converged;

end


%% ============================================================
% Local function 3: Projection
%% ============================================================
function theta = project_theta(theta,sqrtDiagQ)

% Enforce |theta_i| <= sqrt(Q_ii)
theta = sign(theta) .* min(abs(theta),sqrtDiagQ);

end


%% ============================================================
% Local function 4: Off-diagonal L1 objective
%% ============================================================
function obj = offdiag_L1_objective(Q,theta,offMask)

R = theta*theta' - Q;
obj = sum(abs(R(offMask)));

end


%% ============================================================
% Local function 5: PSD handling
%% ============================================================
function [theta, info] = enforce_residual_psd(Q, theta, tol)

% For Q >= 0, Q - theta*theta' >= 0 iff theta is in range(Q) and
% theta' * pinv(Q) * theta <= 1. The numerical range uses a roundoff cutoff.
thetaBefore = theta;
info = struct('applied',false,'thetaScale',1, ...
    'rangeProjectionRelativeChange',0,'thetaRelativeChange',0, ...
    'mahalanobisSquaredBeforeShrink',0, ...
    'minEigenvalueBefore',min(eig(Q-theta*theta')), ...
    'minEigenvalueAfter',NaN);
[V, D] = eig(0.5 * (Q + Q'));
qEig = real(diag(D));
qScale = max(abs(qEig));
pos = qEig > size(Q,1) * eps * qScale;
if all(pos)
    thetaRot = V' * theta;
else
    thetaRot = V(:,pos)' * theta;
    theta = V(:,pos) * thetaRot;
end
info.rangeProjectionRelativeChange = norm(theta - thetaBefore) / max(norm(thetaBefore),realmin);
gamma = sum(thetaRot.^2 ./ qEig(pos));
info.mahalanobisSquaredBeforeShrink = gamma;
alpha = 1;
if gamma >= 1
    % A machine-level interior margin avoids an artificial negative eigenvalue.
    alpha = max(0, 1 - 16 * size(Q,1) * eps) / sqrt(gamma);
end
theta = alpha * theta;
info.thetaScale = alpha;
info.thetaRelativeChange = norm(theta - thetaBefore) / max(norm(thetaBefore),realmin);
info.applied = info.thetaRelativeChange > 16 * size(Q,1) * eps;
info.minEigenvalueAfter = min(eig(Q - theta*theta'));
if info.minEigenvalueAfter < -tol * max(norm(Q,'fro'),realmin)
    error('NC:PSDProjectionFailure','PSD feasibility map exceeded the relative numerical tolerance.');
end

end


function [A, info] = repair_psd_matrix(A, tol, allowRepair, labelText)

A = 0.5 * (A + A');
info = psd_matrix_info(A);

scaleA = max(norm(A, 'fro'),realmin);
absTol = tol * scaleA;
if info.minEigenvalueBefore >= 0
    info.minEigenvalueAfter = info.minEigenvalueBefore;
    return;
end

if ~allowRepair && info.minEigenvalueBefore < -absTol
    error('%s is not positive semidefinite. Minimum eigenvalue: %.6g.', ...
        labelText, info.minEigenvalueBefore);
elseif ~allowRepair
    info.minEigenvalueAfter = info.minEigenvalueBefore;
    return;
end

[V, D] = eig(A);
eigVals = real(diag(D));
eigVals(eigVals < 0) = 0;
A = V * diag(eigVals) * V';
A = 0.5 * (A + A');

info.repaired = true;
info.minEigenvalueAfter = min(eig(A));

end


function info = psd_matrix_info(A)

eigVals = eig(0.5 * (A + A'));
info = struct();
info.repaired = false;
info.minEigenvalueBefore = min(eigVals);
info.minEigenvalueAfter = info.minEigenvalueBefore;

end

