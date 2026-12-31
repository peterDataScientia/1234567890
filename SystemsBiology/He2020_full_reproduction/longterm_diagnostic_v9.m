function longterm_diagnostic_v9()
% Diagnostic variants only. No fit, no change to deposited code.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology');
out=fullfile(root,'He2020_full_reproduction','results','longterm_diagnostic_v9');
if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
src=fileread('he2020_main.m');m=regexp(src,'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p0=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p0)==59);
raw=readcell(fullfile(root,'datasets','He2020','12800873','rsif20200339_si_007.xlsx'));
P=cell2mat(raw(1:59,2:401));assert(isequal(size(P),[59 400]));
V=[p0 P(:,271) P(:,36) P(:,76)];names=["nominal","set271","set36","set76"];
regimens=["continuous_no_resistance","continuous_resistance","alternate_E2dep_palbo","alternate_ICI_palbo"];
variants=["logistic_phase","exponential_phase","logistic_global","exponential_global"];
R=table();E=table();
for b=1:4
 for k=1:4
  uncapped=mod(k,2)==0;globalclock=k>=3;
  for j=1:4
   [t,x,drug,err]=resistance_run(V(:,b),j,uncapped,globalclock);
   norm=E2ICIpalbo_assignval(x(:,1:14));K=V(57,b);
   assert(all(isfinite(norm),'all')&&all(norm(7,:)>0));
   if ~uncapped,assert(max(norm(7,:))<=K+1e-3);end
   T=table(repmat(names(b),numel(t),1),repmat(variants(k),numel(t),1),repmat(regimens(j),numel(t),1),t/24,drug,x(:,15),norm(7,:)',norm(2,:)',norm(5,:)','VariableNames',{'vector','variant','regimen','day','palbociclib_uM','res','cell','cyclinD1_total','ppRb'});
   R=[R;T];E=[E;table(names(b),variants(k),regimens(j),K,norm(7,36),norm(7,39),norm(7,end),err,'VariableNames',{'vector','variant','regimen','original_K','cell_day35','cell_day38','cell_day60','res_analytic_max_abs_error'})];
  end
 end
end
writetable(R,fullfile(out,'trajectories.csv'));writetable(E,fullfile(out,'endpoints.csv'));
fprintf('Completed %d trajectories, max Eq40 error %.4g\n',height(E),max(E.res_analytic_max_abs_error));disp(E);
end
function [T,X,drug,maxerr]=resistance_run(p,j,uncapped,globalclock)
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
    sol=ode23tb(@(t,X)res_rhs(t,X,p,ici,e2,palbo,dep,j~=1,uncapped,globalclock*edges(k)),[0 duration],y,opt);
    assert(sol.x(end)>=duration);xx=deval(sol,tt)';assert(all(isfinite(xx),'all')&&isreal(xx));
    eq=.1*palbo*(j~=1);expected=eq+(y(15)-eq)*exp(-.001*tt);
    maxerr=max(maxerr,max(abs(xx(:,15)-expected)));
    y=xx(end,:)';
    if k>1,tt=tt(2:end);xx=xx(2:end,:);end
    T=[T;edges(k)+tt];X=[X;xx];drug=[drug;repmat(palbo,numel(tt),1)];
end
assert(numel(T)==61&&maxerr<1e-4);
end
function f=res_rhs(t,x,p,ici,e2,palbo,dep,enable,uncapped,offset)
f=E2ICIpalbo_model(t+offset,x(1:14),p,ici,e2,palbo,dep);
r=max(x(15),0);
if enable,f(4)=f(4)+.819*r^4.87/(.06^4.87+r^4.87);end
if uncapped
    f(14)=p(53)/1000*(1+p(54)*x(13)^p(56)/(p(55)^p(56)+x(13)^p(56)))*x(14);
end
f(15,1)=1e-4*palbo*enable-1e-3*x(15);
end
function status=guard(~,~,~,st)
if toc(st)>2,error('He2020:IntegrationTimeout','Integration exceeded 2 seconds');end
status=0;
end
