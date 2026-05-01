% Plotting MTS solutions or Modal solutions
plotsize = [5 3 500 600];

Show_modal_Sol_opt = (Show_modal_Sol_opt & Modal_Sol_opt);
if Show_MTS_Sol_opt || Show_modal_Sol_opt
    figDisp = figure('Name','Displacement','position',plotsize);
    figVel  = figure('Name','Velocity'    ,'position',plotsize);
    figAcc  = figure('Name','Acceleration','position',plotsize);

    for Gdof = 1:n
        Adof = find(S2WAdof==Gdof); Bdof = find(S2WBdof==Gdof);

        if Show_modal_Sol_opt & ~isempty(Adof) & ~isempty(Bdof)
            legendcell = {'Modal','MTS $\Omega^A$','MTS $\Omega^B$'};
        elseif ~isempty(Adof) & ~isempty(Bdof)
            legendcell = {'MTS $\Omega^A$','MTS $\Omega^B$'};
        elseif Show_modal_Sol_opt
            legendcell = {'Modal','MTS'};
        else
            legendcell = {'MTS'};
        end

        figure(figDisp); clf; hold on;
        if Show_modal_Sol_opt; plot(time_mode,ug_mode(:,Gdof),'k'); end
        if ~isempty(Adof) & Show_MTS_Sol_opt; plot(time_dta,da_history(:,Adof),'r--'); end
        if ~isempty(Bdof) & Show_MTS_Sol_opt; plot(time_dtb,db_history(:,Bdof),'g-.'); end
        xlabel('Time'); ylabel('Disp');
        title(strcat('DOF = ',num2str(Gdof)))
        legend(legendcell,'location','best');

        figure(figVel); clf; hold on;
        if Show_modal_Sol_opt; plot(time_mode,ugdot_mode(:,Gdof),'k'); end
        if ~isempty(Adof) & Show_MTS_Sol_opt; plot(time_dta,va_history(:,Adof),'r--'); end
        if ~isempty(Bdof) & Show_MTS_Sol_opt; plot(time_dtb,vb_history(:,Bdof),'g-.'); end
        xlabel('Time'); ylabel('Vel');
        title(strcat('DOF = ',num2str(Gdof)))
        legend(legendcell,'location','best');

        figure(figAcc); clf; hold on;
        if Show_modal_Sol_opt; plot(time_mode,ugddot_mode(:,Gdof),'k'); end
        if ~isempty(Adof) & Show_MTS_Sol_opt; plot(time_dta,aa_history(:,Adof),'r--'); end
        if ~isempty(Bdof) & Show_MTS_Sol_opt; plot(time_dtb,ab_history(:,Bdof),'g-.'); end
        xlabel('Time'); ylabel('Acc');
        title(strcat('DOF = ',num2str(Gdof)))
        legend(legendcell,'location','best');
        
        pause;
    end
    close all
end