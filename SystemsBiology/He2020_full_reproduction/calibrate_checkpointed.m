function calibrate_checkpointed(k)
% Native MATLAB bounded warm-start pilot, not the unpublished original fit.
% Only the fixed calibration partition is used by the optimizer.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology');
out=fullfile(root,'He2020_full_reproduction','results','checkpoints');
if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
src=fileread('he2020_main.m');m=regexp(src,'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p0=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p0)==59);
raw=readcell(fullfile(root,'datasets','He2020','12800873','rsif20200339_si_007.xlsx'));
cohort=cell2mat(raw(1:59,2:401));assert(isequal(size(cohort),[59 400]));
variable=find(max(cohort,[],2)>min(cohort,[],2));
data=readtable(fullfile(root,'He2020_full_reproduction','results','calibration','calibration_partition.csv'),'TextType','string');
use=data.time_h>0 & data.sd>0;
fit=data(data.partition=="calibration" & use,:);
names=["ER","other_proteins","joint_proteins","palbociclib","proliferation","all_variable"];
p=p0;
if k>1
    s=load(fullfile(out,sprintf('stage_%02d.mat',k-1)),'p');
    p=s.p;
end
if k==7
    % Holdout evaluated once, after all six stages; never used to select parameters.
    test=data(data.partition=="prediction_holdout" & use,:);
    data.published_prediction=predict_rows(p0,data);
    data.pilot_prediction=predict_rows(p,data);
    writetable(data,fullfile(out,'prediction_comparison.csv'));
    writetable(table((1:59)',p0,p,ismember((1:59)',variable),'VariableNames',{'index','published_nominal','pilot_fitted','variable_in_cohort'}),fullfile(out,'parameter_comparison.csv'));
    summary=struct('matlab_release',version('-release'),'solver','ode23tb','stages_completed',6,'fit_rows',height(fit),'holdout_rows',height(test),'variable_parameters',numel(variable),'nominal_calibration_cost',cost(p0,fit),'pilot_calibration_cost',cost(p,fit),'nominal_holdout_cost',cost(p0,test),'pilot_holdout_cost',cost(p,test),'limitations','Warm-start pilot with bounded optimizer: original initialization, exact bounds, seeds, acceptance threshold and normalization not fully recoverable. Not exact published parameter identification.');
    fid=fopen(fullfile(out,'summary.json'),'w');fprintf(fid,'%s\n',jsonencode(summary,'PrettyPrint',true));fclose(fid);disp(summary);
    return
end
er=intersect([1:8,58:59],variable);other=intersect(setdiff(9:52,[16,17]),variable);
palbo=intersect([16,17],variable);growth=intersect(53:57,variable);
protein=fit(fit.observable~="cell" & fit.condition~="E2palbo1uM",:);
grp={er,other,union(er,other),palbo,growth,variable};
targets={protein(protein.observable=="ER_total",:),protein,protein,fit(fit.condition=="E2palbo1uM",:),fit(fit.observable=="cell",:),fit};
idx=grp{k};d=targets{k};assert(~isempty(idx)&&~isempty(d));
rng(2020+k,'twister');prior=p;n=numel(idx);
lb=log(0.9)*ones(1,n);ub=log(1.1)*ones(1,n);
baseline=cost(prior,d);assert(baseline<1e12,'Baseline trajectory invalid or timed out');
bestCost=baseline;best=zeros(1,n);evals=0;invalid=0;st=tic;
partial=fullfile(out,sprintf('partial_%02d.mat',k));
save(partial,'prior','p','bestCost','evals','invalid');
fprintf('Stage %d %s baseline %.8g, %d parameters, %d observations\n',k,names(k),baseline,n,height(d));
population=lb+(ub-lb).*rand(10,n);population(1,:)=0;
opts=optimoptions('ga','PopulationSize',10,'MaxGenerations',1,'MaxStallGenerations',1,'MaxTime',15,'Display','off','UseParallel',false,'InitialPopulationMatrix',population);
[u,gav]=ga(@objective,n,[],[],[],[],lb,ub,[],opts);
[~,fv]=fminsearch(@objective,best,optimset('MaxFunEvals',16,'MaxIter',10,'Display','off'));
p=prior;p(idx)=prior(idx).*exp(best(:));
% Store valid best vector before proceeding to the next stage.
save(fullfile(out,sprintf('stage_%02d.mat',k)),'p','prior','best','baseline','bestCost','evals','invalid');
result=table(k,names(k),n,height(d),baseline,gav,fv,bestCost,evals,invalid,toc(st),'VariableNames',{'stage','name','n_parameters','n_data','cost_before','ga_cost','fminsearch_cost','cost_after','evaluations','invalid_evaluations','elapsed_seconds'});
writetable(result,fullfile(out,sprintf('stage_%02d.csv',k)));
fprintf('Stage %d %s %.8g -> %.8g, evaluations %d, invalid %d\n',k,names(k),baseline,bestCost,evals,invalid);
delete(partial);
    function f=objective(u)
        f=1e12;u=u(:)';
        if toc(st)>35 || evals>=40 || any(~isfinite(u)) || any(u<lb) || any(u>ub),return,end
        evals=evals+1;
        candidate=prior;candidate(idx)=prior(idx).*exp(u(:));
        f=cost(candidate,d);
        if f>=1e12,invalid=invalid+1;end
        if f<bestCost
            bestCost=f;best=u;p=candidate;
            save(partial,'prior','p','bestCost','evals','invalid');
        end
    end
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
