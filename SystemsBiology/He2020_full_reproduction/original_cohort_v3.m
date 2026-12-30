function original_cohort_v3(mode,batch)
% He et al. 2020, doi:10.1098/rsif.2020.0339. New work only.
% Calibration partition and stage-06 vector are frozen inputs.
if nargin<2,batch=0;end
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology');
out=fullfile(root,'He2020_full_reproduction','results','original_cohort_v3');
if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
src=fileread('he2020_main.m');m=regexp(src,'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p0=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p0)==59);
raw=readcell(fullfile(root,'datasets','He2020','12800873','rsif20200339_si_007.xlsx'));
original=cell2mat(raw(1:59,2:401));assert(isequal(size(original),[59 400]));
variable=find(max(original,[],2)>min(original,[],2));assert(numel(variable)==44);
prior=load(fullfile(root,'He2020_full_reproduction','results','checkpoints','stage_06.mat'),'p');pilot=prior.p;
data=readtable(fullfile(root,'He2020_full_reproduction','results','calibration','calibration_partition.csv'),'TextType','string');
use=data.time_h>0 & data.sd>0;
fit=data(data.partition=="calibration" & use,:);assert(height(fit)==84);
cases=["E2","E2dep","E2ICI500nM","E2palbo1uM","E2depICI500nM","E2deppalbo1uM"];
labels=["cMyc","cyclinD1_total","ER_total","p21_total","ppRb","Rb_total","cell"];
times=[0 4 24:24:168]';
switch mode
case 'original'
    P=original; C=nan(400,1); B=ceil((1:400)'/100); N=400; A=400;
    for j=1:400,C(j)=cost(P(:,j),fit);end
    save(fullfile(out,'frozen_cohort.mat'),'P','C','B','N','A','variable');
    writetable(table((1:400)',C,'VariableNames',{'set','calibration_cost'}),fullfile(out,'original_costs.csv'));
    fprintf('Original cohort finite costs %d/400\n',sum(C<1e12));
case 'cohort'
    % Fixed acceptance threshold: published nominal's calibration-only cost.
    % Each batch is seeded independently; log-uniform independent perturbations
    % around the stage-06 pilot, with equal choice of 2%, 5%, or 10% scale.
    % No holdout data read by cost(). No claim of original optimizer recovery.
    assert(batch>=1&&batch<=4);
    cap=cost(p0,fit);assert(cap<1e12); rng(20201230+batch,'twister');
    P=nan(59,100); C=nan(100,1);attempts=nan(250,4);n=0;a=0;st=tic;
    scales=[.02,.05,.10];
    path=fullfile(out,sprintf('cohort_batch_%02d.mat',batch));
    while n<100 && a<250 && toc(st)<85
        a=a+1;scale=scales(randi(3));v=pilot;
        v(variable)=pilot(variable).*exp(log(1-scale)+(log(1+scale)-log(1-scale))*rand(numel(variable),1));
        f=cost(v,fit); accept=f<=cap;
        attempts(a,:)=[a,scale,f,accept];
        if accept,n=n+1;P(:,n)=v;C(n)=f;end
        if mod(a,10)==0,save(path,'P','C','attempts','n','a','cap','batch');end
    end
    save(path,'P','C','attempts','n','a','cap','batch');
    writetable(array2table(attempts(1:a,:),'VariableNames',{'candidate','scale','calibration_cost','accepted'}),fullfile(out,sprintf('attempts_%02d.csv',batch)));
    fprintf('Cohort batch %d accepted %d/100 from %d proposals; threshold %.8g\n',batch,n,a,cap);
case 'freeze'
    P=[];C=[];B=[];A=0;
    for j=1:4
        s=load(fullfile(out,sprintf('cohort_batch_%02d.mat',j)));
        P=[P,s.P(:,1:s.n)];C=[C;s.C(1:s.n)];B=[B;repmat(j,s.n,1)];A=A+s.a;
    end
    assert(all(isfinite(P),'all')&&all(P>0,'all'));
    assert(all(P(setdiff(1:59,variable),:)==pilot(setdiff(1:59,variable)),'all'));
    assert(size(unique(P','rows'),1)==size(P,2));
    N=size(P,2);assert(N>0);
    save(fullfile(out,'frozen_cohort.mat'),'P','C','B','N','A','variable');
    names="p"+string(1:59);
    writetable([table((1:N)',B,C,'VariableNames',{'set','batch','calibration_cost'}),array2table(P','VariableNames',cellstr(names))],fullfile(out,'frozen_cohort.csv'));
    cv=std(P,0,2)./mean(P,2);ocv=std(original,0,2)./mean(original,2);
    writetable(table((1:59)',ismember((1:59)',variable),mean(P,2),std(P,0,2),cv,ocv,'VariableNames',{'index','variable','mean','sd','reconstructed_cv','published_cv'}),fullfile(out,'parameter_uncertainty.csv'));
    fprintf('Frozen cohort %d unique sets, %d proposed, cost %.4f to %.4f\n',N,A,min(C),max(C));
case 'uncertainty'
    % Only after frozen cohort: predict the fixed holdout and central 98% bands.
    s=load(fullfile(out,'frozen_cohort.mat'));P=s.P;N=s.N;
    j0=(batch-1)*100+1;j1=min(batch*100,N);
    test=data(data.partition=="prediction_holdout" & use,:);assert(height(test)==46);
    ids=j0:j1;Y=nan(7,numel(times),numel(cases),numel(ids));H=nan(numel(ids),1);st=tic;
    path=fullfile(out,sprintf('uncertainty_%02d.mat',batch));
    for j=1:numel(ids)
        if toc(st)>85,break,end
        try
            Y(:,:,:,j)=trajectory(P(:,ids(j)),cases,times);
            H(j)=cost(P(:,ids(j)),test);
        catch e
            fprintf('Prediction set %d failed: %s\n',ids(j),e.identifier);
        end
        if mod(j,10)==0,save(path,'Y','H','ids');end
    end
    save(path,'Y','H','ids');fprintf('Uncertainty batch %d valid %d/%d\n',batch,sum(isfinite(H)&H<1e12),numel(ids));
case 'bands'
    s=load(fullfile(out,'frozen_cohort.mat'));Y=nan(7,numel(times),numel(cases),0);H=[];ids=[];
    for j=1:4
        u=load(fullfile(out,sprintf('uncertainty_%02d.mat',j)));Y=cat(4,Y,u.Y);H=[H;u.H];ids=[ids,u.ids];
    end
    valid=squeeze(all(all(all(isfinite(Y),1),2),3));valid=valid(:);
    [oo,tt,cc]=ndgrid(1:7,1:numel(times),1:numel(cases));
    Q=reshape(Y,[],size(Y,4))';Q=Q(valid,:);
    assert(~isempty(Q),'No valid ensemble trajectories');
    pct=prctile(Q,[1 50 99],1);
    rows=table(reshape(cases(cc(:)),[],1),reshape(labels(oo(:)),[],1),times(tt(:)),pct(1,:)',pct(2,:)',pct(3,:)','VariableNames',{'condition','observable','time_h','q01','median','q99'});
    writetable(rows,fullfile(out,'central98_prediction_bands.csv'));
    writetable(table(ids(:),H,valid,'VariableNames',{'set','holdout_cost','trajectory_valid'}),fullfile(out,'frozen_holdout_scores.csv'));
    summary=struct('target',400,'accepted',s.N,'attempts',s.A,'complete_400',s.N==400,'valid_ensemble_trajectories',sum(valid),'valid_holdout_scores',sum(isfinite(H)&H<1e12),'calibration_min',min(s.C),'calibration_median',median(s.C),'calibration_max',max(s.C),'holdout_median',median(H(isfinite(H)&H<1e12)),'acceptance_rule','calibration cost <= published nominal calibration cost; independent bounded log-uniform proposals; holdout evaluated only after freeze');
    writejson(fullfile(out,'cohort_summary.json'),summary);disp(summary);
case 'sensitivity'
    % Eq. 43, 44 calibrated parameters, 7 outputs, six conditions, day 7.
    % Nominal published vector and new calibration vector analyzed separately.
    V=[p0,pilot];names=["published_nominal","checkpoint_pilot"];
    for b=1:2
        v=V(:,b);base=trajectory(v,cases,[0;168]);base=reshape(base(:,end,:),7,[]);
        n=0;rows=cell(numel(variable)*7*numel(cases),8);
        for j=variable(:)'
            plus=v;minus=v;plus(j)=v(j)*1.05;minus(j)=v(j)*.95;
            try
                x=trajectory(plus,cases,[0;168]);y=trajectory(minus,cases,[0;168]);
                x=reshape(x(:,end,:),7,[]);y=reshape(y(:,end,:),7,[]);
                S=(x-y)./(.1*base);
            catch
                x=nan(size(base));y=x;S=x;
            end
            for c=1:numel(cases)
                for o=1:7
                    n=n+1;rows(n,:)={names(b),j,cases(c),labels(o),base(o,c),x(o,c),y(o,c),S(o,c)};
                end
            end
        end
        T=cell2table(rows,'VariableNames',{'vector','parameter','condition','observable','baseline','plus5','minus5','sensitivity'});
        writetable(T,fullfile(out,sprintf('sensitivity_%s.csv',names(b))));
        fprintf('Sensitivity %s finite %d/%d coefficients\n',names(b),sum(isfinite(T.sensitivity)),height(T));
    end
case 'resistance'
    % Figure 8: 60 d, one-week switches, continuous palbo comparator.
    % Eq 40 and 41 constants from supplement p.14; no re-estimation.
    V=[p0,pilot];names=["published_nominal","checkpoint_pilot"];
    regimens=["continuous_no_resistance","continuous_resistance","alternate_E2dep_palbo","alternate_ICI_palbo"];
    R=table();E=table();
    for b=1:2
        v=V(:,b);
        for j=1:4
            [t,x,drug,err]=resistance_run(v,j);
            norm=E2ICIpalbo_assignval(x(:,1:14));
            T=table(repmat(names(b),numel(t),1),repmat(regimens(j),numel(t),1),t/24,drug,x(:,15),norm(7,:)',norm(2,:)',norm(5,:)','VariableNames',{'vector','regimen','day','palbociclib_uM','res','cell','cyclinD1_total','ppRb'});
            R=[R;T];
            E=[E;table(names(b),regimens(j),norm(7,31),norm(7,end),norm(2,end),norm(5,end),err,'VariableNames',{'vector','regimen','cell_day30','cell_day60','cyclinD1_day60','ppRb_day60','res_analytic_max_abs_error'})];
            fprintf('Resistance %s %s day60 cells %.5g; Eq40 analytic error %.3g\n',names(b),regimens(j),norm(7,end),err);
        end
    end
    writetable(R,fullfile(out,'resistance_trajectories.csv'));writetable(E,fullfile(out,'resistance_endpoints.csv'));
otherwise,error('Unknown mode');
end
end
function writejson(path,s)
fid=fopen(path,'w');fprintf(fid,'%s\n',jsonencode(s,'PrettyPrint',true));fclose(fid);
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
