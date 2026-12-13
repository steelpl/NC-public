function S=test_seasonal(outDir)
% Test seasonal estimation, transfer of scales and explicit fallback paths.
if nargin<1,outDir='results';end
state=rng;prior=warning('on','NC:SeasonalFallback');
cleanup=onCleanup(@()restore_state(state,prior)); %#ok<NASGU>
rng(17013,'twister');
t=(datetime(2020,1,1):datetime(2022,12,31))';
ph=2*pi*(day(t,'dayofyear')-1)./day(datetime(year(t),12,31),'dayofyear');
x=sin(ph);y=cos(3*ph);z=sin(5*ph);
X=[3+2*x+.3*y,-1+1.6*x+.45*z];
[E,th,r,f]=NC(X,t);assert(f.pair.usable && f.pair.seasonal.accepted);
assert(strcmp(f.pair.method,'seasonal-amplitude') && ~f.pair.fallback);
assert(strcmp(f.pair.status,'beta') && strcmp(f.pair.publicationStatus,'unpublished'));
truthErr=abs(f.pair.gainRatio-.8);assert(truthErr<1e-12);
assert(norm(f.pair.seasonal.amplitude-[2 1.6])<1e-12);
Q=cov(X);[E2,t2,r2,u]=NC(Q,struct('pairGainRatio',.8));
assert(norm(E-E2,'fro')<1e-11 && norm(th-t2)<1e-11 && norm(r-r2)<1e-11);
assert(abs(f.standardizedObjective-u.standardizedObjective)<1e-12);
[n,a,~,info]=SNRest(X,t,1);assert(isequaln(info.info,f));
[~,~,~,force]=SNRest(X,t,1,struct('pairGainRatio',.75));
assert(force.info.pair.gainRatio==.75 && strcmp(force.info.pair.method,'supplied'));
[~,~,~,sw]=NC(fliplr(X),t);assert(abs(sw.pair.gainRatio*f.pair.gainRatio-1)<1e-12);
% Irregular observations, leap years, translation and unit changes.
worst=zeros(1,4);rep=100;
for i=1:rep
    T=X+.03*randn(size(X));T(rand(size(X))<.14)=NaN;
    ok=all(isfinite(T),2);
    [N,b,~,h]=SNRest(T,t);assert(h.info.pair.seasonal.accepted);
    assert(h.info.sample.nUsed==nnz(ok) && h.info.sample.nMissing==nnz(~ok));
    [~,~,~,j]=NC(T(ok,:),t(ok));k=h.info.pair.gainRatio;
    c=10.^(4*rand(1,2)-2);off=randn(1,2);
    [Ns,bs,~,h2]=SNRest(T.*c+off,t,1);
    [Nr,br,~,h3]=SNRest(fliplr(T),t,1);
    v=SNRopt(N,b);vs=SNRopt(Ns,bs).*c';vr=flipud(SNRopt(Nr,br));
    worst=max(worst,[abs(j.pair.gainRatio-k),abs(log(h2.info.pair.gainRatio/(k*c(2)/c(1)))),...
        abs(k*h3.info.pair.gainRatio-1),max(norm(vs-v),norm(vr-v))/norm(v)]);
end
assert(all(worst<1e-9));
% Verify the default warning and an optional strict workflow.
lastwarn('');evalc('[~,~,~,f]=NC(X(1:600,:),t(1:600));');[~,id]=lastwarn;
assert(strcmp(id,'NC:SeasonalFallback') && f.pair.assumedEqualResponse);
warning('off','NC:SeasonalFallback');
check_hold(f,'fewer-than-three-years');
strict=struct('pairFallback','error');
reject(@()NC(X(1:600,:),t(1:600),strict),'NC:SeasonalUnsupported');
reject(@()NC(Q,strict),'NC:DatesRequired');
reject(@()NC(X,t,struct('pairFallback','typo')),'NC:InvalidFallback');
reject(@()NC(X,t(1:end-1)),'NC:InvalidDates');
reject(@()NC(X,flipud(t)),'NC:InvalidDates');
tt=t;tt(2)=tt(1)+hours(2);reject(@()NC(X,tt),'NC:InvalidDates');
tt=t;tt(2)=NaT;reject(@()NC(X,tt),'NC:InvalidDates');
reject(@()NC(X*NaN,t),'NC:InsufficientData');
T=X;T(1,1)=Inf;reject(@()NC(T,t),'NC:InvalidSeries');
[~,~,~,f]=NC([x sin(ph+pi/3)],t);check_hold(f,'phase-difference');
[~,~,~,f]=NC([y+.03*x z+.03*x],t);check_hold(f,'weak-annual-cycle');
[~,~,~,f]=NC([x x.*(1+2*(year(t)==2022))],t);check_hold(f,'unstable-amplitude-ratio');
ok=day(t,'dayofyear')<=25;[~,~,~,f]=NC(X(ok,:),t(ok));check_hold(f,'fewer-than-90-days');
ok=year(t)~=2022 | day(t,'dayofyear')<=15;
[~,~,~,f]=NC(X(ok,:),t(ok));check_hold(f,'sparse-year');
[~,~,~,f]=NC([x ones(size(x))],t);check_hold(f,'unresolved-amplitude');
assert(~f.pair.usable);
for p=[3 4 6]
    A=randn(length(t),p);A(1,2)=NaN;
    [E1,t1,r1,f1]=NC(A,t);[E2,t2,r2,f2]=NC(cov(A(2:end,:)));
    assert(isequaln({E1,t1,r1,rmfield(f1,'sample')},{E2,t2,r2,f2}));
end
S=array2table([rep truthErr worst],'VariableNames',{'RandomRuns','KnownRatioError',...
    'GapsError','ScaleLogError','ReverseRatioError','WeightError'});
disp(S);if ~isfolder(outDir),mkdir(outDir);end
writetable(S,fullfile(outDir,'seasonal_tests.csv'));
fprintf('PASS: seasonal, weak-signal, timing, multi-input and unit tests.\n');
end
function check_hold(f,why)
assert(strcmp(f.pair.status,'beta') && strcmp(f.pair.publicationStatus,'unpublished'));
assert(f.pair.fallback && ~f.pair.seasonal.accepted && f.pair.gainRatio==1);
assert(strcmp(f.pair.seasonal.reason,why) && strcmp(f.pair.method,'equal-fallback'));
end
function reject(fun,id)
try
    fun();
catch ex
    assert(strcmp(ex.identifier,id),'Unexpected exception %s',ex.identifier);
    return
end
error('test:ExpectedError','Expected %s.',id);
end
function restore_state(s,w)
rng(s);warning(w);
end
