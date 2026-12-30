function reproduce_native_matlab
% Executes the unedited deposited He et al. 2020 MATLAB script using native ode23tb.
% Source DOI 10.1098/rsif.2020.0339; Figshare CC BY 4.0.
% Shell stages copies with MATLAB-required filenames in RUNNER_TEMP.
set(groot,'DefaultFigureVisible','off');
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
run('he2020_main.m');
% The original script starts with "clear"; obtain paths and define output variables AFTER it runs.
out=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology','He2020_matlab','results');
if ~exist(out,'dir'), mkdir(out); end
conditions={'E2';'E2dep';'E2ICI500nM';'E2depICI500nM';'E2palbo1uM';'E2deppalbo1uM'};
T={tE2;tE2dep;tE2ICI;tE2depICI;tE2palbo;tE2deppalbo};
X={xE2;xE2dep;xE2ICI;xE2depICI;xE2palbo;xE2deppalbo};
O={simresultE2;simresultE2dep;simresultE2ICI;simresultE2depICI;simresultE2palbo;simresultE2deppalbo};
means={OutE2proCounter.mean;OutE2depproCounter.mean;OutE2ICI500nMproCounter.mean;OutE2depICI500nMproCounter.mean;OutE2palbo1uMproCounter.mean;OutE2deppalbo1uMproCounter.mean};
sems={OutE2proCounter.sem;OutE2depproCounter.sem;OutE2ICI500nMproCounter.sem;OutE2depICI500nMproCounter.sem;OutE2palbo1uMproCounter.sem;OutE2deppalbo1uMproCounter.sem};
varnames={'ER','E2ER','ICIER','cyclinD1','cyclinD1p21','cyclinD1palbo','cMyc','p21','cyclinE','cyclinEp21','Rb','pRb','ppRb','cell','cMyc_fold','cyclinD1_total_fold','ER_total_fold','p21_total_fold','ppRb_fold','Rb_total_fold','cell_fold'};
trajectories=table(); cellComparison=table(); metrics=table();
py=readtable(fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology','He2020_reproduction','results','trajectories.csv'),'TextType','string');
assert(isequal(size(X{1},2),14) && numel(PAR)==59);
for i=1:numel(conditions)
    n=length(T{i});
    assert(all(isfinite(X{i}),'all') && all(isfinite(O{i}),'all'));
    temp=[table(repmat(string(conditions{i}),n,1),T{i},'VariableNames',{'condition','time_h'}),array2table([X{i},O{i}'],'VariableNames',varnames)];
    trajectories=[trajectories;temp];
    prior=py(py.condition==string(conditions{i}),:);
    assert(isequal(prior.time_h,T{i}));
    delta=abs(prior{:,varnames}-temp{:,varnames});
    tt=tpro(:)*24;
    [found,loc]=ismember(tt,T{i});assert(all(found));
    pred=O{i}(7,loc)';
    obs=means{i}(:); sem=sems{i}(:);
    cellComparison=[cellComparison;table(repmat(string(conditions{i}),length(tt),1),tt,tt/24,obs,sem,pred,prior.cell_fold(loc),pred-obs,'VariableNames',{'condition','time_h','time_day','observed_mean','observed_sem','matlab_simulated','python_simulated','matlab_residual'})];
    metrics=[metrics;table(string(conditions{i}),obs(end),pred(end),prior.cell_fold(loc(end)),sqrt(mean((pred(2:end)-obs(2:end)).^2)),max(delta(:,1:14),[],'all'),max(delta(:,15:end),[],'all'),'VariableNames',{'condition','day7_observed','day7_matlab','day7_python','matlab_rmse_excluding_baseline','max_abs_state_delta','max_abs_fold_delta'})];
end
writetable(trajectories,fullfile(out,'matlab_trajectories.csv'));
writetable(cellComparison,fullfile(out,'cell_comparison.csv'));
writetable(metrics,fullfile(out,'matlab_python_metrics.csv'));
% Observed protein means and SEM supplied by the author's main script.
proteins={'cMyc','cyclinD1_total','ER_total','p21_total','ppRb','Rb_total'};
protCases={2,OutE2depprotein.mean,OutE2depprotein.sem,ttimedata,1:6;...
3,OutE2ICI500nMprotein.mean,OutE2ICI500nMprotein.sem,ttimedata,1:6;...
4,OutE2depICI500nMprotein.mean,OutE2depICI500nMprotein.sem,ttimedata,1:6;...
5,OutE2palbo1uMprotein.mean,OutE2palbo1uMprotein.sem,tpro,[1,5];...
6,OutE2deppalbo1uMprotein.mean,OutE2deppalbo1uMprotein.sem,tpro,[1,5]};
proteinComparison=table();proteinMetrics=table();
for k=1:size(protCases,1)
    i=protCases{k,1}; avg=protCases{k,2}; stderr=protCases{k,3}; days=protCases{k,4}; inds=protCases{k,5};
    hrs=round(days(:)*24);[found,loc]=ismember(hrs,T{i});assert(all(found));
    prior=py(py.condition==string(conditions{i}),:);
    for j=1:numel(inds)
        ix=inds(j);p=O{i}(ix,loc)';v=avg(j,:)';e=stderr(j,:)';pyp=prior{loc,varnames{14+ix}};
        proteinComparison=[proteinComparison;table(repmat(string(conditions{i}),numel(hrs),1),repmat(string(proteins{ix}),numel(hrs),1),hrs,v,e,p,pyp,p-v,'VariableNames',{'condition','protein','time_h','observed_mean','observed_sem','matlab_simulated','python_simulated','matlab_residual'})];
        proteinMetrics=[proteinMetrics;table(string(conditions{i}),string(proteins{ix}),sqrt(mean((p(2:end)-v(2:end)).^2)),max(abs(p-pyp)),'VariableNames',{'condition','protein','matlab_rmse_excluding_baseline','max_abs_matlab_python_delta'})];
    end
end
writetable(proteinComparison,fullfile(out,'protein_comparison.csv'));
writetable(proteinMetrics,fullfile(out,'protein_metrics.csv'));
% Save author-generated figures; report export failures separately from numerical success.
figs=findall(groot,'Type','figure');[~,order]=sort([figs.Number]);figs=figs(order);
figdir=fullfile(out,'author_script_figures');if ~exist(figdir,'dir'),mkdir(figdir);end
figstatus=table();
for i=1:numel(figs)
    file=sprintf('figure_%02d.png',i);
    try
        exportgraphics(figs(i),fullfile(figdir,file),'Resolution',150);
        status="saved";note="";
    catch ME
        status="export_failed";note=string(ME.message);
    end
    figstatus=[figstatus;table(i,string(file),status,note,'VariableNames',{'figure_index','filename','status','note'})];
end
writetable(figstatus,fullfile(out,'figure_manifest.csv'));
summary=struct('matlab_version',version,'release',version('-release'),'solver','ode23tb','relative_tolerance',opt.RelTol,'absolute_tolerance',opt.AbsTol,'source_script_unmodified',true,'conditions',numel(conditions),'states',size(X{1},2),'parameter_values',numel(PAR),'cell_rows',height(cellComparison),'protein_rows',height(proteinComparison),'protein_series',height(proteinMetrics),'figures_generated',numel(figs),'figures_saved',sum(figstatus.status=="saved"),'max_abs_normalized_trajectory_delta',max(metrics.max_abs_fold_delta),'max_abs_state_trajectory_delta',max(metrics.max_abs_state_delta));
fid=fopen(fullfile(out,'audit.json'),'w');fprintf(fid,'%s\n',jsonencode(summary,'PrettyPrint',true));fclose(fid);
disp(summary);disp(metrics);
end
