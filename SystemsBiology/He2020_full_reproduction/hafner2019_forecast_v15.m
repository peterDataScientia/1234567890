function hafner2019_forecast_v15()
% Frozen v13 candidates. Reads no Hafner numeric outcomes.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology','He2020_full_reproduction');
out=fullfile(root,'results','hafner_forecast_v15');if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
m=regexp(fileread('he2020_main.m'),'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p)==59);
names=["original_logistic","gompertz_frozen","recalibrated_logistic"];
K=[37.3859,5492.80271653059,45.514105075652];s=[1,1.00071952871892,.969219574622229];
assert(abs(p(57)-K(1))<1e-8);
opt=odeset('RelTol',1e-8,'AbsTol',1e-9);
x0=ones(14,1);x0([3 6])=0;
[t,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
assert(t(end)>=1000);y0=x(end,:)';y0([3 6])=0;y0(14)=0;
doses=unique([0,.00031623,.001,.0031623,.0033333,.01,.031623,.031667,.1,.31623,1,3.1623,10]);
tt=(0:144)';A=zeros(numel(tt),numel(doses));
for j=1:numel(doses)
 sol=ode23tb(@(t,x)rhs(t,x,p,doses(j)),[0 144],y0,opt);
 xx=deval(sol,tt);A(:,j)=xx(14,:)';
 assert(all(isfinite(A(:,j)))&&all(diff(A(:,j))>0));
end
T=table();F=table();
for k=1:3
 if k==2,N=exp(log(K(k))*(-expm1(-s(k)*A/log(K(k)))));
 else,N=K(k)./(1+(K(k)-1)*exp(-s(k)*A));end
 assert(all(N>0,'all')&&all(diff(N)>0,'all'));
 for j=1:numel(doses)
  T=[T;table(repmat(names(k),numel(tt),1),repmat(doses(j),numel(tt),1),tt,N(:,j),'VariableNames',{'model','dose_uM','time_h','N_norm'})];
  if j==1,continue,end
  for time=[24 36 48 60 72 84 96 120]
   F=[F;make_row(names(k),doses(j),time,time-24,time+24,"centered48",N(:,j),N(:,1))];
   if time>=48,F=[F;make_row(names(k),doses(j),time,time-48,time,"trailing48",N(:,j),N(:,1))];end
  end
  F=[F;make_row(names(k),doses(j),72,0,72,"endpoint72",N(:,j),N(:,1))];
 end
end
writetable(T,fullfile(out,'frozen_cell_trajectories.csv'));writetable(F,fullfile(out,'frozen_GR_predictions.csv'));disp(F(1:5,:));
end
function f=rhs(t,x,p,d)
 f=E2ICIpalbo_model(t,x,p,0,.01,d,0);z=max(x(13),0);
 f(14)=p(53)/1000*(1+p(54)*z^p(56)/(p(55)^p(56)+z^p(56)));
end
function T=make_row(model,dose,time,a,b,window,N,C)
 denom=log(C(b+1)/C(a+1));assert(denom>1e-6);
 g=2^(log(N(b+1)/N(a+1))/denom)-1;
 assert(isfinite(g));
 T=table(model,dose,time,a,b,window,g,'VariableNames',{'model','dose_uM','time_h','start_h','end_h','window','predicted_GR'});
end
