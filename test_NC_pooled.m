function test_NC_pooled
Q=[1 .8;.8 1];
[E,t,r,p]=NC(Q,struct('lagCov',[.8 .648],'links',50));
assert(p.valid && abs(p.gain-.9)<1e-12 && abs(E(1,2))<1e-12)
assert(norm(Q-E-t*t','fro')<1e-12 && all(abs(r-t.^2)<1e-12))
assert(min(eig(p.lower))>-1e-12 && all(p.lower(:)<=p.upper(:)))
[~,~,~,p]=NC(Q,struct('lagCov',[.95 .95],'links',50));
assert(strcmp(p.status,'incompatible'))
[~,~,~,p]=NC(Q,struct('lagCov',[-.1 .3],'links',50));
assert(strcmp(p.status,'nonpositive-pool'))
[~,~,~,p]=NC(Q,struct('lagCov',[.1 .3],'links',29));
assert(strcmp(p.status,'insufficient-links'))
[~,~,~,p]=NC(Q,struct('lagCov',[.5 .5;-.1 -.1;NaN NaN],'links',[60;30;1]));
assert(abs(p.signalRange(1)-.3)<1e-12)
d=(1:180)'; X=[sin(d/8)+.3*cos(d*2),1.2*sin(d/8)+.4*sin(d*3)];
X(15,1)=NaN; d(50:end)=d(50:end)+1;
dates=datetime(2021,1,1)+days(d);
[E,~,~,p]=NC(X,dates);
assert(p.valid && p.links(1)==176)
[F,~,~,q]=NC(fliplr(X),dates);
assert(norm(F-flipud(fliplr(E)),'fro')<1e-10 && abs(q.gain*p.gain-1)<1e-10)
assert(strcmp(p.pair.status,'beta') && strcmp(p.pair.method,'pooled-IVd'))
[Z,~,~,z]=NC(X,dates,struct('minLinks',500));
assert(all(isnan(Z(:))) && ~z.pair.usable && ~z.pair.fallback)
[~,~,~,v]=NC(X,dates,struct('lags',[1 3]));
assert(isequal(v.lags,[1;3]))
disp('NC pooled tests passed')
end
