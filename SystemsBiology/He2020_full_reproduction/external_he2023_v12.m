function external_he2023_v12()
% Frozen transfer: no access to He2023 response data.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology','He2020_full_reproduction');
out=fullfile(root,'results','external_he2023_v12');
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
m=regexp(fileread('he2020_main.m'),'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p)==59);
S=readtable(fullfile(root,'results','e2_inverse_v11','fit_summary.csv'));
e2level=S.effective_E2_uM;assert(abs(e2level-3.10155317997562e-5)<1e-12);
x0=ones(14,1);x0([3 6])=0;
opt=odeset('RelTol',1e-6,'AbsTol',1e-6);
[t,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
assert(t(end)>=1000);y0=x(end,:)';y0([3 6])=0;y0(end)=1;y0=[y0;0];
names=["deposited_logistic_nores","published_logistic_resistance","exponential_original_e2_resistance","reconstructed_exponential_resistance"];
reg=["palbo250_E2dep","palbo500_ICI500","palbo750_ICI500","palbo750_overlap_ICI500"];
T=table();
for v=1:4
 for j=1:4
  if j==1, edges=[0 7 14 21 28]; P=[.25 0 .25 0]; I=[0 0 0 0]; D=[0 1 0 1];
  elseif j==2,edges=[0 7 14 21 28];P=[.5 0 .5 0];I=[0 .5 0 .5];D=[0 0 0 0];
  elseif j==3,edges=[0 7 14 21 28];P=[.75 0 .75 0];I=[0 .5 0 .5];D=[0 0 0 0];
  else,edges=[0 6 7 14 20 21 28];P=[.75 .75 0 .75 .75 0];I=[0 .5 .5 0 .5 .5];D=zeros(1,6);end
  y=y0; days=[]; X=[];
  for k=1:numel(P)
   d=24*(edges(k+1)-edges(k));tt=(0:24:d)';
   ee=.01;dep=logical(D(k));
   if dep,ee=p(58);if v==4,ee=e2level;dep=false;end,end
   st=tic;oo=odeset(opt,'OutputFcn',@(t,x,flag)guard(t,x,flag,st));
   sol=ode23tb(@(t,x)rhs(t,x,p,I(k),ee,P(k),dep,v),[0 d],y,oo);
   assert(sol.x(end)>=d);xx=deval(sol,tt)';
   assert(all(isfinite(xx),'all')&&isreal(xx)&&all(xx(:,14)>0));
   eq=.1*P(k)*(v~=1);expected=eq+(y(15)-eq)*exp(-.001*tt);
   assert(max(abs(xx(:,15)-expected))<1e-4);
   y=xx(end,:)';if k>1,tt=tt(2:end);xx=xx(2:end,:);end
   days=[days;edges(k)+tt/24];X=[X;xx];
  end
  assert(isequal(days,(0:28)'));
  T=[T;table(repmat(names(v),29,1),repmat(reg(j),29,1),days,X(:,14),X(:,15),'VariableNames',{'model','regimen','day','predicted','resistance'})];
 end
end
writetable(T,fullfile(out,'predictions_frozen.csv'));disp(T(1:5,:));
end
function f=rhs(t,x,p,ici,e2,palbo,dep,v)
f=E2ICIpalbo_model(t,x(1:14),p,ici,e2,palbo,dep);
r=max(x(15),0);
if v~=1,f(4)=f(4)+.819*r^4.87/(.06^4.87+r^4.87);end
if v>=3,f(14)=p(53)/1000*(1+p(54)*x(13)^p(56)/(p(55)^p(56)+x(13)^p(56)))*x(14);end
f(15,1)=1e-4*palbo*(v~=1)-1e-3*x(15);
end
function status=guard(~,~,~,st)
if toc(st)>2,error('He2020:IntegrationTimeout','Segment exceeded 2 seconds');end
status=0;
end
