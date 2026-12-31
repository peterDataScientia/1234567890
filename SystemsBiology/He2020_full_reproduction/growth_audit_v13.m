function growth_audit_v13()
% Development only. No He2023 or combined-treatment holdout outcomes used.
root=fullfile(getenv('GITHUB_WORKSPACE'),'SystemsBiology','He2020_full_reproduction');
out=fullfile(root,'results','growth_audit_v13');if ~isfolder(out),mkdir(out);end
cd(fullfile(getenv('RUNNER_TEMP'),'he2020_native'));
m=regexp(fileread('he2020_main.m'),'PAR\s*=\s*\[([\s\S]*?)\];','tokens','once');
p=sscanf(strrep(strrep(m{1},'...',''),';',' '),'%f');assert(numel(p)==59);
cal=["E2","E2dep","E2ICI500nM","E2palbo1uM"];
treat=[.01 0 0 0;p(58) 0 0 1;.01 .5 0 0;.01 0 1 0];
% Extract only author-deposited calibration arrays from source, not prediction arrays.
src=fileread('he2020_main.m');
obs=[];raw=[];A=[];G=[];time=[];condition=strings(0,1);
audit=readtable(fullfile(root,'results','figure_audit_v2','normalization','cell_normalization.csv'),'TextType','string');
audit=audit(ismember(audit.condition,cal),:);
assert(height(audit)==20);
x0=ones(14,1);x0([3 6])=0;
opt=odeset('RelTol',1e-8,'AbsTol',1e-9);
[t,x]=ode23tb(@(t,X)E2ICIpalbo_model(t,X,p,0,.01,0,0),[0 1000],x0,opt);
assert(t(end)>=1000);y0=x(end,:)';y0([3 6])=0;y0(14)=1;
for j=1:4
 q=audit(audit.condition==cal(j),:);q=sortrows(q,'time_h');assert(isequal(q.time_h,[0;24;72;144;168]));
 tt=q.time_h;
 v=treat(j,:);
 % Cell state does not feed back into molecular states; integrate instantaneous growth rate.
 y=y0;y(14)=0;
 sol=ode23tb(@(t,x)exposure(t,x,p,v),[0 168],y,opt);
 aa=deval(sol,tt);aa=aa(14,:)';
 sol2=ode23tb(@(t,x)E2ICIpalbo_model(t,x,p,v(2),v(1),v(3),v(4)),[0 168],y0,opt);
 xx=deval(sol2,tt);native=xx(14,:)';
 assert(max(abs(native-predict(aa,1,p(57),"logistic")))<1e-4);
 A=[A;aa(2:end)];G=[G;native(2:end)];time=[time;tt(2:end)];
 obs=[obs;q.author_mean(2:end)];raw=[raw;q.mean(2:end)];condition=[condition;repmat(cal(j),4,1)];
end
assert(numel(A)==16&&all(A>0)&all(obs>0)&all(raw>0));
T=table(condition,time,obs,raw,A,G,'VariableNames',{'condition','time_h','author_mean','recomputed_mean','cumulative_growth','native_prediction'});
writetable(T,fullfile(out,'calibration_exposure.csv'));
% Profile K to show identifiability, not a biological estimate of capacity.
Kgrid=unique(sort([logspace(log10(25),4,61),p(57)]));types=["logistic","gompertz","exponential"];
profiles=table();fit=table();cv=table();pred=table();
for target=1:2
 Y=obs;label="author_deposited";if target==2,Y=raw;label="recomputed_raw_mean";end
 for k=1:numel(types)
  typ=types(k);ks=Kgrid;if typ=="exponential",ks=Inf;end
  [P,best]=profile(A,Y,typ,ks);P.target=repmat(label,height(P),1);profiles=[profiles;P];
  yhat=predict(A,best.scale,best.K,typ);
  fit=[fit;table(label,typ,best.K,best.scale,best.log_rmse,sqrt(mean((yhat-Y).^2)),best.K==min(ks),best.K==max(ks),'VariableNames',{'target','model','K','scale','log_rmse','rmse','lower_K_boundary','upper_K_boundary'})];
  pred=[pred;table(repmat(label,16,1),repmat(typ,16,1),condition,time,Y,yhat,'VariableNames',{'target','model','condition','time_h','observed','predicted'})];
  for j=1:4
   tr=condition~=cal(j);te=~tr;
   [~,b]=profile(A(tr),Y(tr),typ,ks);
   yh=predict(A(te),b.scale,b.K,typ);
   cv=[cv;table(label,typ,cal(j),b.K,b.scale,sqrt(mean((log(yh)-log(Y(te))).^2)),sqrt(mean((yh-Y(te)).^2)),'VariableNames',{'target','model','omitted_calibration_regimen','K','scale','log_rmse','rmse'})];
  end
 end
 yhat=G;
 fit=[fit;table(label,"original_fixed_logistic",p(57),1,sqrt(mean((log(yhat)-log(Y)).^2)),sqrt(mean((yhat-Y).^2)),false,false,'VariableNames',fit.Properties.VariableNames)];
 pred=[pred;table(repmat(label,16,1),repmat("original_fixed_logistic",16,1),condition,time,Y,yhat,'VariableNames',pred.Properties.VariableNames)];
end
writetable(profiles,fullfile(out,'K_profile.csv'));writetable(fit,fullfile(out,'calibration_metrics.csv'));writetable(cv,fullfile(out,'regimen_cv.csv'));writetable(pred,fullfile(out,'calibration_predictions.csv'));disp(fit);disp(cv);
end
function f=exposure(t,x,p,v)
 f=E2ICIpalbo_model(t,x,p,v(2),v(1),v(3),v(4));
 z=max(x(13),0);
 f(14)=p(53)/1000*(1+p(54)*z^p(56)/(p(55)^p(56)+z^p(56)));
end
function y=predict(a,s,K,typ)
 if typ=="logistic",y=K./(1+(K-1)*exp(-s*a));
 elseif typ=="gompertz",y=exp(log(K)*(-expm1(-s*a/log(K))));
 else,y=exp(s*a);end
end
function [P,b]=profile(A,Y,typ,ks)
 P=table();
 for K=ks
  obj=@(s)mean((log(predict(A,s,K,typ))-log(Y)).^2);
  s=fminbnd(obj,.25,4,optimset('TolX',1e-7,'Display','off'));
  P=[P;table(typ,K,s,sqrt(obj(s)),'VariableNames',{'model','K','scale','log_rmse'})];
 end
 [~,idx]=min(P.log_rmse);b=P(idx,:);
end
