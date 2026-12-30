function [tout,simresultresult,xout] = E2depICIpalbo_sim(odefun,PAR,ICI,palbo,abema,tspan,x0,changemedia,E2in,...
    RelTolval,AbsTolval)
option = odeset('RelTol',RelTolval,'AbsTol',AbsTolval);
tout = [];
xout = [];
t1 = tspan(1);
if ~isempty(changemedia)
    for i = 1 : numel(changemedia)
        t2 = changemedia(i) * 24;tspan1 = t1:1:t2;
        [t,xsteady] = odefun(@(t,X)E2depICIpalbo_model(t,X,PAR,ICI,palbo,abema),tspan1,x0,option);
        tout = [tout;t];
        xout = [xout;xsteady];
        x0 = xsteady(end,:);
        x0(1) = E2in;
        x0(end) = x0(end);
        t1 = t(end);
    end
    if tout(end) < tspan(end)
        tspan1 = tout(end):1:tspan(end);
        x0 = xout(end,:);
        x0(1) = E2in;
        x0(end) = x0(end);
        [t,xsteady] = odefun(@(t,X)E2depICIpalbo_model(t,X,PAR,ICI,palbo,abema),tspan1,x0,option);
        tout = [tout;t];
        xout = [xout;xsteady];
    end
else
    [tout,xout] = odefun(@(t,X)E2depICIpalbo_model(t,X,PAR,ICI,palbo,abema),tspan,x0,option);
end
simresultresult = E2depICIpalbo_assignval(xout);
end