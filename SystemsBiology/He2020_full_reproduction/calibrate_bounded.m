function calibrate_bounded
% Bounded reproduction of published GA -> fminsearch strategy.
% The original optimizer code, manual starting values, seed, exact bounds
% and cohort acceptance threshold are not deposited. This is a warm-start pilot.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology');
out=fullfile(root,'He2020_full_reproduction','results','calibration');if ~exist(out,'dir'),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
% Source main already ran successfully in the native reproduction workflow.
% Obtain parameter vector from unedited text, not by running plots again.
src=fileread('he2020_main.m');m=regexp(src,'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p0=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p0)==59);
file=fullfile(root,'datasets','He2020','12800873','rsif20200339_si_007.xlsx');
raw=readcell(file);cohort=cell2mat(raw(1:59,2:401));assert(isequal(size(cohort),[59 400]));
assert(all(isfinite(cohort),'all') && all(cohort>0,'all'));
pc=readtable(fullfile(root,'He2020_matlab','results','protein_comparison.csv'),'TextType','string');
cc=readtable(fullfile(root,'He2020_matlab','results','cell_comparison.csv'),'TextType','string');
data=[table(pc.condition,pc.protein,pc.time_h,pc.observed_mean,pc.observed_sem,'VariableNames',{'condition','observable','time_h','observed','sem'});...
table(cc.condition,repmat("cell",height(cc),1),cc.time_h,cc.observed_mean,cc.observed_sem,'VariableNames',{'condition','observable','time_h','observed','sem'})];
data.sd=data.sem*sqrt(3);data.partition=repmat("calibration",height(data),1);
data.partition(ismember(data.condition,["E2depICI500nM","E2deppalbo1uM"]))="prediction_holdout";
data.use=data.time_h>0 & data.sd>0;
fit=data(data.partition=="calibration" & data.use,:);test=data(data.partition=="prediction_holdout" & data.use,:);
assert(all(fit.sd>0) && all(test.sd>0));
writetable(data,fullfile(out,'calibration_partition.csv'));
% Preserve parameters fixed across the published cohort; manually tuned start
% is unavailable. The nominal published solution is only a warm-start.
variable=find(max(cohort,[],2)>min(cohort,[],2));
er=intersect([1:8,58:59],variable);other=intersect(setdiff(9:52,[16,17]),variable);
palbo=intersect([16,17],variable);growth=intersect(53:57,variable);
protein=fit(fit.observable~="cell" & fit.condition~="E2palbo1uM",:);
grp={er,other,union(er,other),palbo,growth,variable};
targets={protein(protein.observable=="ER_total",:),protein,protein,fit(fit.condition=="E2palbo1uM",:),fit(fit.observable=="cell",:),fit};
names=["ER","other_proteins","joint_proteins","palbociclib","proliferation","all_variable"];
rng(2020,'twister');
p=p0;stageRows=table();
start=tic;budget=420;
initialFit=cost(p0,fit);initialTest=cost(p0,test);
% Re-score original 400 parameter vectors using reconstructed cost and held-out observations.
% Retain failed rows, do not impute data. Cap the audit phase at 180 seconds.
C=nan(400,3);
for i=1:400
    if toc(start)>180, break; end
    C(i,:)=[i,cost(cohort(:,i),fit),cost(cohort(:,i),test)];
    if mod(i,40)==0,fprintf('cohort rescoring %d/400\n',i);end
end
ct=array2table(C,'VariableNames',{'set','calibration_objective','holdout_objective'});
writetable(ct,fullfile(out,'published_cohort_objectives.csv'));
for k=1:numel(grp)
    idx=grp{k}; d=targets{k};
    if isempty(idx)||isempty(d)||toc(start)>budget,continue,end
    prior=p; priorCost=cost(prior,d);
    lb=log(0.8)*ones(1,numel(idx));ub=log(1.2)*ones(1,numel(idx));
    fun=@(u) bounded_cost(u,prior,idx,d,lb,ub,start,budget);
    population=lb+(ub-lb).*rand(12,numel(idx));population(1,:)=0;
    opts=optimoptions('ga','PopulationSize',12,'MaxGenerations',2,'MaxStallGenerations',2,'MaxTime',max(1,min(45,budget-toc(start))),'Display','off','UseParallel',false,'InitialPopulationMatrix',population);
    [u,gav]=ga(fun,numel(idx),[],[],[],[],lb,ub,[],opts);
    [u2,fv]=fminsearch(fun,u,optimset('MaxFunEvals',35,'MaxIter',20,'Display','off'));
    best=best_vector([zeros(1,numel(idx));u(:)';u2(:)'],fun);
    p(idx)=prior(idx).*exp(best(:));finalCost=cost(p,d);
    stageRows=[stageRows;table(names(k),numel(idx),height(d),priorCost,gav,fv,finalCost,toc(start),'VariableNames',{'stage','n_parameters','n_data','cost_before','ga_cost','fminsearch_cost','cost_after','elapsed_seconds'})];
    fprintf('%s weighted objective %.5g -> %.5g\n',names(k),priorCost,finalCost);
end
writetable(stageRows,fullfile(out,'optimization_stages.csv'));
writetable(table((1:59)',p0,p,ismember((1:59)',variable),'VariableNames',{'index','published_nominal','pilot_fitted','variable_in_cohort'}),fullfile(out,'parameter_comparison.csv'));
% Compare the curves on the identical fixed calibration/holdout partition.
data.published_prediction=predict_rows(p0,data);data.pilot_prediction=predict_rows(p,data);
writetable(data,fullfile(out,'prediction_comparison.csv'));
finalFit=cost(p,fit);finalTest=cost(p,test);
summary=struct('matlab_release',version('-release'),'solver','ode23tb','objective','sum squared residual / SD^2; SD = published SEM * sqrt(3), zero-time omitted','fit_rows',height(fit),'holdout_rows',height(test),'variable_parameters',numel(variable),'stages_completed',height(stageRows),'published_nominal_calibration_cost',initialFit,'published_nominal_holdout_cost',initialTest,'pilot_calibration_cost',finalFit,'pilot_holdout_cost',finalTest,'cohort_vectors_rescored',sum(isfinite(C(:,2)) & C(:,2)<1e12),'cohort_vectors_attempted',sum(isfinite(C(:,1))),'elapsed_seconds',toc(start),'optimizer','bounded pilot MATLAB ga then fminsearch; seed 2020; 12 population, 2 generations, 35 local evals; warm start published values','limitations','Not exact original calibration: original manual initialization, bounds, optimizer seed and cohort selection unavailable; raw normalization unreconciled; published means used with script time points; palbociclib group uses directly named variable parameters, not unidentified third parameter; no new 400 parameter vectors generated.');
fid=fopen(fullfile(out,'calibration_summary.json'),'w');fprintf(fid,'%s\n',jsonencode(summary,'PrettyPrint',true));fclose(fid);disp(summary);
end
function u=best_vector(a,fun)
f=zeros(size(a,1),1);for i=1:size(a,1),f(i)=fun(a(i,:));end
[~,j]=min(f);u=a(j,:);
end
function f=bounded_cost(u,p,idx,d,lb,ub,st,budget)
if toc(st)>budget || any(u(:)'<lb)||any(u(:)'>ub),f=1e12;return,end
p(idx)=p(idx).*exp(u(:));f=cost(p,d);
end
function f=cost(p,d)
try
    y=predict_rows(p,d); v=(y-d.observed)./d.sd;
    if any(~isfinite(v)),f=1e12;else,f=sum(v.^2);end
catch
    f=1e12;
end
end
function y=predict_rows(p,d)
opt=odeset('RelTol',1e-6,'AbsTol',1e-6);
x0=ones(14,1);x0([3 6])=0;
[~,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
y0=x(end,:)';y0([3 6])=0;y0(end)=1;
cases=unique(d.condition); y=nan(height(d),1);
labels=["cMyc","cyclinD1_total","ER_total","p21_total","ppRb","Rb_total","cell"];
for k=1:numel(cases)
    c=cases(k); dep=startsWith(c,"E2dep");ici=.5*contains(c,"ICI");palbo=1*contains(c,"palbo");e2=.01;if dep,e2=p(58);end
    ix=find(d.condition==c);
    times=unique([0;d.time_h(ix)]);if numel(times)==1,times=[0;1];end
    [t,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,ici,e2,palbo,dep),times,y0,opt);
    if size(x,1)~=length(times) || any(~isfinite(x),'all') || ~isreal(x),error('Invalid trajectory');end
    o=E2ICIpalbo_assignval(x);
    for j=ix'
        r=find(labels==d.observable(j),1);q=find(t==d.time_h(j),1);
        y(j)=o(r,q);
    end
end
end
