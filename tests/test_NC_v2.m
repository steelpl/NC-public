function out=test_NC_v2(outDir)
%TEST_NC_V2 Verification independent of the simulation scores.
% Compare every return value including nested info with the renamed v1.1.0.
if nargin<1, outDir=''; end
assert(strcmpi(which('NC'),fullfile(fileparts(fileparts(mfilename('fullpath'))),'NC.m')),...
    'Run from the repository root with addpath(''tests'').');
state=rng; cleanup=onCleanup(@() rng(state)); %#ok<NASGU>
rng(12062026,'twister');
opt=struct('pairGainRatio',1);
Q=[1.25 1;1 1.75];
[E,t,r,f]=NC(Q,opt);
assert(norm(E-diag([.25 .75]),'fro')<1e-12);
assert(norm(t-ones(2,1))<1e-12 && norm(r-1./diag(Q))<1e-12);
assert(strcmp(f.FitClass,'pair-constrained') && ~f.physicalErrorIdentified && f.p2Underdetermined);
assert(strcmp(f.pair.status,'beta') && strcmp(f.pair.publicationStatus,'unpublished'));
assert(f.pair.usable && strcmp(f.pair.method,'supplied'));
assert(~f.pair.assumedEqualResponse && f.pair.uniqueGivenConstraint);
assert(abs(f.pair.psdSignalMax-1.1875)<1e-12 && ~f.pair.atPSDLimit);
assert(norm(WA(E)-[.75;.25])<1e-11);
[N,a,snr,fit]=SNRest(Q,4,opt);
assert(norm(N-E/4,'fro')<1e-12 && norm(a-t/2)<1e-12 && norm(snr-[4;4/3])<1e-12);
assert(norm(SNRopt(N,a)-2*(Q\t))<1e-11 && isequaln(f,fit.info));
lastwarn(''); prior=warning('on','NC:AssumedEqualResponse');
restore=onCleanup(@()warning(prior)); %#ok<NASGU>
evalc('[E0,t0,r0,f0]=NC(Q);');
[~,wid]=lastwarn;
assert(strcmp(wid,'NC:AssumedEqualResponse') && f0.pair.assumedEqualResponse);
assert(f0.pair.fallback && strcmp(f0.pair.method,'equal-covariance-only'));
assert(strcmp(f0.pair.status,'beta') && strcmp(f0.pair.publicationStatus,'unpublished'));
assert(isequaln(E,E0) && isequaln(t,t0) && isequaln(r,r0));
invalid={0,-1,NaN,Inf,[1 1],1i,'1'};
for i=1:numel(invalid)
    caught=false;
    try
        NC(Q,struct('pairGainRatio',invalid{i}));
    catch ex
        caught=strcmp(ex.identifier,'NC:InvalidPairGainRatio');
    end
    assert(caught);
end
% Cases with diagonal degeneracy, no positive signal, and singular Q.
[Ed,td,rd,fd]=NC(diag([0 2]),opt);
assert(isequal(Ed,diag([0 2])) && all(td==0) && isnan(rd(1)) && fd.pair.noSignal);
[~,td,~,fd]=NC(zeros(2),opt); assert(fd.pair.noSignal && all(td==0));
for c=[-.8 0]
    [Ez,tz,~,fz]=NC([1 c;c 1],opt);
    assert(all(tz==0) && fz.pair.noSignal && ~fz.pair.usable && abs(Ez(1,2)-c)<1e-12);
end
[Es,ts,~,fs]=NC([1 2;2 4],struct('pairGainRatio',2));
assert(norm(Es,'fro')<1e-12 && norm(ts-[1;2])<1e-12 && fs.pair.atPSDLimit);
[~,ts,~,fs]=NC([1 2;2 4],opt);
assert(fs.pair.noSignal && all(ts==0) && strcmp(fs.pair.reason,'incompatible-rank-one'));
[~,~,~,fr]=NC([1 1.01;1.01 1],opt);
assert(fr.inputPSDRepaired && fr.feasiblePSD);
try
    NC([1 1.01;1.01 1],struct('pairGainRatio',1,'repairInputPSD',false));
    error('test:AcceptedInvalid','Expected rejection of indefinite Q.');
catch ex
    assert(contains(ex.message,'not positive semidefinite'));
end
Qb=[1.25 1.42;1.42 1.75];
[Eb,tb,~,fb]=NC(Qb,opt);
assert(fb.pair.atPSDLimit && fb.psdRepairApplied && min(eig(Eb))>-1e-12);
assert(abs(tb(1)^2-1/sum(Qb\ones(2,1)))<1e-12);
[~,~,~,fb]=NC(Qb,struct('pairGainRatio',1,'enforcePSD',false));
assert(~fb.psdEnforced && ~fb.feasiblePSD && ~fb.psdRepairApplied);
% Numerical reference: inverse-action PSD bound in correlation units.
% Also verify unit changes, reciprocal k, both vector and covariance output.
m=2000; worst=zeros(1,6);
for j=1:m
    sd=10.^(6*rand(2,1)-3);
    k=10^(4*rand-2);
    c=1.998*rand-.999;
    C=[1 c;c 1]; U=C.*(sd*sd');
    g=[1;k]./sd;
    cap=1/(g'*(C\g));
    sRef=min(max(U(1,2)/k,0),cap);
    uRef=g*sqrt(sRef);
    [E,t,r,f]=NC(U,struct('pairGainRatio',k));
    assert(f.feasiblePSD && f.feasibleDiagonal && f.decompositionRelativeError<1e-12);
    [Er,tr,rr,fr]=NC(U([2 1],[2 1]),struct('pairGainRatio',1/k));
    z=10.^(6*rand(2,1)-3);
    [Eu,tu,ru,fu]=NC(U.*(z*z'),struct('pairGainRatio',k*z(2)/z(1)));
    inverseErr=norm(t./sd-uRef,inf);
    swapErr=max([norm((E-Er([2 1],[2 1]))./(sd*sd'),'fro'),norm((t-flipud(tr))./sd), ...
        norm(r-flipud(rr)),abs(f.standardizedObjective-fr.standardizedObjective)]);
    unitErr=max([norm((E-Eu./(z*z'))./(sd*sd'),'fro'),norm((t-tu./z)./sd),...
        norm(r-ru),abs(f.standardizedObjective-fu.standardizedObjective)]);
    objErr=abs(f.standardizedObjective-2*abs(c-uRef(1)*uRef(2)));
    dirErr=abs(t(2)-k*t(1))/max(norm(t,Inf),realmin);
    psdErr=max(0,-min(eig(E./(sd*sd'))));
    worst=max(worst,[inverseErr swapErr unitErr objErr dirErr psdErr]);
end
assert(max(worst)<1e-10);
% Include sign conflict, degeneracy, exact, constrained and PSD repairs.
fixed={eye(3),ones(3),[1 .5 .5;.5 1 .1;.5 .1 1],...
    [1 .7 .4;.7 1 .6;.4 .6 1],[1 .3 -.2;.3 1 .1;-.2 .1 1],...
    diag([1 0 2]),[1 1.2 0;1.2 1 .1;0 .1 1],eye(4),ones(4),zeros(5)};
ncases=0;
for j=1:numel(fixed)
    compare_v1(fixed{j},struct()); ncases=ncases+1;
end
for p=[3 4 5 6 8 10]
    for j=1:24
        n=12+j;
        X=randn(n,p)+randn(n,1)*randn(1,p);
        if mod(j,4)==0, X(:,end)=X(:,1); end
        if mod(j,4)==1, X=X.*(10.^(6*rand(1,p)-3)); end
        o=struct();
        if mod(j,3)==0, o=struct('nRandomStarts',2,'randomSeed',32); end
        if mod(j,5)==0, o.enforcePSD=false; end
        compare_v1(cov(X),o); ncases=ncases+1;
    end
end
out=table(m,ncases,worst(1),worst(2),worst(3),worst(4),worst(5),worst(6),...
    'VariableNames',{'NPairRandom','NRegression','MaxReferenceDiff','MaxSwapDiff',...
    'MaxScaleDiff','MaxObjectiveDiff','MaxRatioDiff','MaxPSDViolation'});
if ~isempty(outDir)
    if ~exist(outDir,'dir'), mkdir(outDir); end
    writetable(out,fullfile(outDir,'test_summary.csv'));
end
disp(out);
fprintf('PASS. N>=3: all outputs identical including info in %d tests.\n',ncases);
end

function compare_v1(Q,opt)
[E0,t0,r0,f0]=NC_v110(Q,opt);
[E,t,r,f]=NC(Q,opt);
assert(isequaln({E0,t0,r0,f0},{E,t,r,f}));
% A pair-only option must have no effect on any diagnostic for N >= 3.
opt.pairGainRatio=1.3;
[E,t,r,f]=NC(Q,opt);
assert(isequaln({E0,t0,r0,f0},{E,t,r,f}));
end
