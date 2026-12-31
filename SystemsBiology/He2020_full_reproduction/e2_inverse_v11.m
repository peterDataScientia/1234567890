function e2_inverse_v11()
% Inverse reconstruction only; nominal 59-vector unchanged. Never fit cell number.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology');
out=fullfile(root,'He2020_full_reproduction','results','e2_inverse_v11');
if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
src=fileread('he2020_main.m');m=regexp(src,'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p)==59);
reference=readtable(fullfile(root,'He2020_full_reproduction','figure_reference_v9','figure8_vector_reference.csv'),'TextType','string');
fit=reference(reference.regimen=="alternate_E2dep_palbo" & ismember(reference.observable,["cyclinD1_total","ppRb"]),:);
assert(height(fit)==118&&all(ismember(fit.day,1:59)));
assert(~any(fit.observable=="cell"));clear reference
lo=min(p(58:59));hi=max(p(58:59));assert(lo>0&&hi>lo);
C=table(); opts=optimset('TolX',1e-5,'MaxFunEvals',40,'MaxIter',40,'Display','off');
f0=objective(log(lo));f1=objective(log(hi));
[z,fval,flag,info]=fminbnd(@objective,log(lo),log(hi),opts);
assert(flag>0);
% Compare boundary candidates as well, based exclusively on protein objective.
[best,ib]=min([f0,fval,f1]);zs=[log(lo),z,log(hi)];z=zs(ib);E2=exp(z);
[t,x,drug,err]=resistance_run(p,3,true,false,E2);norm=E2ICIpalbo_assignval(x(:,1:14));
T=table(t/24,drug,x(:,15),norm(7,:)',norm(2,:)',norm(5,:)','VariableNames',{'day','palbociclib_uM','res','cell','cyclinD1_total','ppRb'});
writetable(T,fullfile(out,'predictions_frozen.csv'));
writetable(C,fullfile(out,'objective_trace.csv'));
S=table(lo,hi,E2,best,f0,f1,height(fit),height(C),flag,info.iterations,err,'VariableNames',{'lower_uM','upper_uM','effective_E2_uM','molecular_mse','lower_mse','upper_mse','fit_points','objective_evaluations','exitflag','iterations','res_analytic_max_abs_error'});
writetable(S,fullfile(out,'fit_summary.csv'));disp(S);
fprintf('FIT FROZEN: E2 %.12g uM, molecular MSE %.8g; cell count not evaluated in objective\n',E2,best);
    function sc=objective(logE2)
        lev=exp(logE2);
        [~,xx,~,~]=resistance_run(p,3,true,false,lev);
        Y=E2ICIpalbo_assignval(xx(:,1:14));
        r1=fit(fit.observable=="cyclinD1_total",:);r2=fit(fit.observable=="ppRb",:);
        e1=Y(2,r1.day+1)'-r1.reference;e2=Y(5,r2.day+1)'-r2.reference;
        a=mean(e1.^2);b=mean(e2.^2);sc=(a+b)/2;assert(isfinite(sc));
        C=[C;table(lev,sc,a,b,'VariableNames',{'E2_uM','molecular_mse','cyclinD1_mse','ppRb_mse'})];
    end
end
function [T,X,drug,maxerr]=resistance_run(p,j,uncapped,globalclock,e2level)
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
        if j==3,dep=false;e2=e2level;else,ici=.5;end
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
