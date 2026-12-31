function parameter_audit_v8()
% Source-preserving audit: no refitting, no holdout data, no K change.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology');
out=fullfile(root,'He2020_full_reproduction','results','parameter_audit_v8');
if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
src=fileread('he2020_main.m');m=regexp(src,'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p0=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p0)==59);
raw=readcell(fullfile(root,'datasets','He2020','12800873','rsif20200339_si_007.xlsx'));
P=cell2mat(raw(1:59,2:401));assert(isequal(size(P),[59 400]));
d=sqrt(mean(log(P./p0).^2,1));[~,nearest]=min(d);assert(nearest==271);
variable=find(max(P,[],2)>min(P,[],2));assert(numel(variable)==44);
[~,~,group]=unique(P','rows');multiplicity=accumarray(group,1);
writetable(table((1:400)',d',P(57,:)',group,multiplicity(group),'VariableNames',{'set','nominal_log_rms','carrying_capacity','duplicate_group','multiplicity'}),fullfile(out,'cohort_identity.csv'));
model=fileread('E2ICIpalbo_model.m');matches=regexp(model,'(?m)^\s*(\w+)\s*=\s*PAR\((\d+)\)','tokens');
map=strings(59,1);for i=1:numel(matches),map(str2double(matches{i}{2}))=string(matches{i}{1});end
map(58)="E2dep1";map(59)="E2dep2";assert(all(strlength(map)>0));
writetable(table((1:59)',string(raw(1:59,1)),map,p0,P(:,nearest),min(P,[],2),median(P,2),max(P,[],2),ismember((1:59)',variable),'VariableNames',{'index','workbook_name','matlab_name','nominal','nearest_set271','cohort_min','cohort_median','cohort_max','variable'}),fullfile(out,'parameter_mapping.csv'));
fprintf('Cohort 400 entries, %d exact distinct; nearest nominal set %d; K range %.7g to %.7g\n',numel(multiplicity),nearest,min(P(57,:)),max(P(57,:)));
V=[p0 P(:,nearest) P(:,36) P(:,76)];names=["nominal","set271","set36","set76"];
cases=["E2","E2dep","E2ICI500nM","E2palbo1uM","E2depICI500nM","E2deppalbo1uM"];
labels=["cMyc","cyclinD1_total","ER_total","p21_total","ppRb","Rb_total","cell"];
fit=readtable(fullfile(root,'He2020_full_reproduction','results','objective_v5','training_rows.csv'),'TextType','string');
assert(height(fit)==84&&all(fit.partition=="calibration"));
C=table();
for b=1:4
 for k=1:4
  z=fit; if mod(k,2)==0,z.time_h=z.workbook_time_h;end
  if k>=3,z.observed=z.raw_mean;z.sd=z.raw_sd;end
  modes=["deposited_day5","deposited_day6","raw_day5","raw_day6"];
  f=cost(V(:,b),z);assert(f<1e12);
  C=[C;table(names(b),modes(k),f,'VariableNames',{'vector','convention','direct_cost'})];
 end
end
writetable(C,fullfile(out,'direct_objective.csv'));disp(C);
% Eq43 for nominal source vector and its nearest deposited cohort member.
for b=1:2
 v=V(:,b);base=trajectory(v,cases,[0;168]);base=reshape(base(:,end,:),7,[]);
 n=0;rows=cell(numel(variable)*7*numel(cases),8);
 for j=variable(:)'
  plus=v;minus=v;plus(j)=v(j)*1.05;minus(j)=v(j)*.95;
  x=trajectory(plus,cases,[0;168]);y=trajectory(minus,cases,[0;168]);x=reshape(x(:,end,:),7,[]);y=reshape(y(:,end,:),7,[]);
  S=(x-y)./(.1*base);
  for c=1:numel(cases),for o=1:7,n=n+1;rows(n,:)={names(b),j,cases(c),labels(o),base(o,c),x(o,c),y(o,c),S(o,c)};end,end
 end
 T=cell2table(rows,'VariableNames',{'vector','parameter','condition','observable','baseline','plus5','minus5','sensitivity'});
 assert(all(isfinite(T.sensitivity)));
 writetable(T,fullfile(out,sprintf('sensitivity_%s.csv',names(b))));
 fprintf('Sensitivity %s: %d finite\n',names(b),height(T));
end
regimens=["continuous_no_resistance","continuous_resistance","alternate_E2dep_palbo","alternate_ICI_palbo"];
R=table();E=table();
for b=1:4
 for j=1:4
  [t,x,drug,err]=resistance_run(V(:,b),j);norm=E2ICIpalbo_assignval(x(:,1:14));K=V(57,b);
  assert(max(norm(7,:))<=K+1e-3);
  T=table(repmat(names(b),numel(t),1),repmat(regimens(j),numel(t),1),t/24,drug,x(:,15),norm(7,:)',norm(2,:)',norm(5,:)','VariableNames',{'vector','regimen','day','palbociclib_uM','res','cell','cyclinD1_total','ppRb'});
  R=[R;T]; E=[E;table(names(b),regimens(j),K,norm(7,36),norm(7,end),max(norm(7,:)),err,'VariableNames',{'vector','regimen','K','cell_day35','cell_day60','cell_max','res_analytic_max_abs_error'})];
 end
end
writetable(R,fullfile(out,'resistance_trajectories.csv'));writetable(E,fullfile(out,'resistance_endpoints.csv'));disp(E);
end
function Y=trajectory(p,cases,times)
x0=ones(14,1);x0([3 6])=0;
st=tic;opt=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@(t,y,flag)guard(t,y,flag,st));
[t,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
assert(t(end)>=1000 && all(isfinite(x),'all') && isreal(x));
y0=x(end,:)';y0([3 6])=0;y0(end)=1;
Y=nan(7,numel(times),numel(cases));
for c=1:numel(cases)
    dep=startsWith(cases(c),"E2dep");ici=.5*contains(cases(c),"ICI");palbo=1*contains(cases(c),"palbo");e2=.01;if dep,e2=p(58);end
    st=tic;opt=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@(t,y,flag)guard(t,y,flag,st));
    sol=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,ici,e2,palbo,dep),[0 times(end)],y0,opt);
    assert(sol.x(end)>=times(end));
    x=deval(sol,times)';assert(all(isfinite(x),'all') && isreal(x));
    Y(:,:,c)=E2ICIpalbo_assignval(x);
end
end
function [T,X,drug,maxerr]=resistance_run(p,j)
x0=ones(14,1);x0([3 6])=0;st=tic;
opt=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@(t,y,flag)guard(t,y,flag,st));
[t,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
assert(t(end)>=1000);y=x(end,:)';y([3 6])=0;y(end)=1;y=[y;0];
T=[];X=[];drug=[];maxerr=0;
if j<3,edges=[0 1440];else,edges=[0:168:1440 1440];end
for k=1:numel(edges)-1
    duration=edges(k+1)-edges(k);palbo=1;ici=0;e2=.01;dep=false;
    if j>=3 && mod(k,2)==1
        palbo=0;
        if j==3,dep=true;e2=p(58);else,ici=.5;end
    end
    tt=(0:24:duration)';st=tic;opt=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@(t,y,flag)guard(t,y,flag,st));
    sol=ode23tb(@(t,X)res_rhs(t,X,p,ici,e2,palbo,dep,j~=1),[0 duration],y,opt);
    assert(sol.x(end)>=duration);xx=deval(sol,tt)';assert(all(isfinite(xx),'all')&&isreal(xx));
    eq=.1*palbo*(j~=1);expected=eq+(y(15)-eq)*exp(-.001*tt);
    maxerr=max(maxerr,max(abs(xx(:,15)-expected)));
    y=xx(end,:)';
    if k>1,tt=tt(2:end);xx=xx(2:end,:);end
    T=[T;edges(k)+tt];X=[X;xx];drug=[drug;repmat(palbo,numel(tt),1)];
end
assert(numel(T)==61&&maxerr<1e-4);
end
function f=res_rhs(t,x,p,ici,e2,palbo,dep,enable)
f=E2ICIpalbo_model(t,x(1:14),p,ici,e2,palbo,dep);
r=max(x(15),0);
if enable,f(4)=f(4)+.819*r^4.87/(.06^4.87+r^4.87);end
f(15,1)=1e-4*palbo*enable-1e-3*x(15);
end
function f=cost(p,d)
try
    y=predict_rows(p,d);v=(y-d.observed)./d.sd;
    if any(~isfinite(v)) || ~isreal(v),f=1e12;else,f=sum(v.^2);end
catch
    f=1e12;
end
end
function y=predict_rows(p,d)
x0=ones(14,1);x0([3 6])=0;
st=tic; opt=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@(t,y,flag)guard(t,y,flag,st));
[ts,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
if ts(end)<1000 || any(~isfinite(x),'all') || ~isreal(x),error('Invalid initial trajectory');end
y0=x(end,:)';y0([3 6])=0;y0(end)=1;
cases=unique(d.condition); y=nan(height(d),1);
labels=["cMyc","cyclinD1_total","ER_total","p21_total","ppRb","Rb_total","cell"];
for k=1:numel(cases)
    c=cases(k); dep=startsWith(c,"E2dep");ici=.5*contains(c,"ICI");palbo=1*contains(c,"palbo");e2=.01;if dep,e2=p(58);end
    ix=find(d.condition==c);
    times=unique([0;d.time_h(ix)]);if numel(times)==1,times=[0;1];end
    st=tic;opt=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@(t,y,flag)guard(t,y,flag,st));
    sol=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,ici,e2,palbo,dep),[times(1) times(end)],y0,opt);
    if sol.x(end)<times(end),error('Incomplete trajectory');end
    x=deval(sol,times)';
    if any(~isfinite(x),'all') || ~isreal(x),error('Invalid trajectory');end
    o=E2ICIpalbo_assignval(x);
    for j=ix'
        r=find(labels==d.observable(j),1);q=find(times==d.time_h(j),1);
        y(j)=o(r,q);
    end
end
end
function status=guard(~,~,~,st)
if toc(st)>2,error('He2020:IntegrationTimeout','Integration exceeded 2 seconds');end
status=0;
end
