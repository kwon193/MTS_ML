% Plotting MTS solutions or ML-MTS solutions
plotsize = [5 3 500 600];

legendcell = {'Ref','MTS','ML-MTS'};

% plot for Lagrange multipliers
figLambda = figure('Name','Lagrange multipliers','position',plotsize);   
for idof = 1:nI
    figure(figLambda); clf;
    subplot(2,1,1);
    plot(time_lambda_ref,lambda_history_ref(:,idof),'k',time_lambda,lambda_history(:,idof),'b-.',time_lambda_NN,lambda_history_NN(:,idof),'r--')
    title(strcat('NN - ',num2str(idof)));
    xlabel('Time'); ylabel('Lagrange multipliers')
    grid on;
    legend(legendcell,'location','best');
    subplot(2,1,2);
    plot(time_lambda,abs(lambda_history(:,idof)-interp1(time_lambda_ref,lambda_history_ref(:,idof),time_lambda)),'b-.')
    hold on;
    plot(time_lambda_NN,abs(lambda_history_NN(:,idof)-interp1(time_lambda_ref,lambda_history_ref(:,idof),time_lambda_NN)),'r--')
    xlabel('Time'); ylabel('Error in Lagrange multipliers')
    if Save_Lambda_opt
        if nI==1
            saveas(gcf,strcat(Save_folder_name,'Lambda.fig'))
            saveas(gcf,strcat(Save_folder_name,'Lambda.png'))
        else
            saveas(gcf,strcat(Save_folder_name,'Lambda_idof',num2str(idof),'.fig'))
            saveas(gcf,strcat(Save_folder_name,'Lambda_idof',num2str(idof),'.png'))
        end        
    end
    
    if idof~=nI && pause_opt; pause; end
end

% plot for kinematic quantities
figDispNN = figure('Name','Displacement','position',plotsize);
figVelNN  = figure('Name','Velocity'    ,'position',plotsize);
figAccNN  = figure('Name','Acceleration','position',plotsize);

for Gdof = 1:n
    Adof = find(S2WAdof==Gdof); Bdof = find(S2WBdof==Gdof);

    figure(figDispNN); clf; hold on;
    if ~isempty(Adof)
        subplot(3,2,1)
        plot(time_dta_ref,da_history_ref(:,Adof),'k',time_dta,da_history(:,Adof),'b-.',time_dta_NN,da_history_NN(:,Adof),'r--')
        xlabel('Time'); ylabel('Disp in $\Omega^A$');
        legend(legendcell,'location','best');
        subplot(3,2,2)
        plot(time_dta,abs(da_history(:,Adof)-interp1(time_dta_ref,da_history_ref(:,Adof),time_dta)),'b-.')
        hold on;
        plot(time_dta_NN,abs(da_history_NN(:,Adof)-interp1(time_dta_ref,da_history_ref(:,Adof),time_dta_NN)),'r--')
        xlabel('Time'); ylabel('Error in Disp in $\Omega^A$');
    end
    if ~isempty(Adof) & ~isempty(Bdof)
        subplot(3,2,3)
        plot(time_dtb_ref,db_history_ref(:,Bdof),'k',time_dtb,db_history(:,Bdof),'b-.',time_dtb_NN,db_history_NN(:,Bdof),'r--')
        xlabel('Time'); ylabel('Disp in $\Omega^B$');
        legend(legendcell,'location','best');
        subplot(3,2,4)
        plot(time_dtb,abs(db_history(:,Bdof)-interp1(time_dtb_ref,db_history_ref(:,Bdof),time_dtb)),'b-.')
        hold on;
        plot(time_dtb_NN,abs(db_history_NN(:,Bdof)-interp1(time_dtb_ref,db_history_ref(:,Bdof),time_dtb_NN)),'r--')
        xlabel('Time'); ylabel('Error in Disp in $\Omega^B$');
        subplot(3,2,[5,6])
        plot(time_dta,abs(da_history(:,Adof)-db_history(1:mAB:end,Bdof)),'b-.', ...
             time_dta_NN,abs(da_history_NN(:,Adof)-db_history_NN(1:mAB:end,Bdof)),'r--')
        xlabel('Time'); ylabel('Drift in Disp');
    elseif ~isempty(Bdof)
        subplot(3,2,1)
        plot(time_dtb_ref,db_history_ref(:,Bdof),'k',time_dtb,db_history(:,Bdof),'b-.',time_dtb_NN,db_history_NN(:,Bdof),'r--')
        xlabel('Time'); ylabel('Disp in $\Omega^B$');
        legend(legendcell,'location','best');
        subplot(3,2,2)
        plot(time_dtb,abs(db_history(:,Bdof)-interp1(time_dtb_ref,db_history_ref(:,Bdof),time_dtb)),'b-.')
        hold on;
        plot(time_dtb_NN,abs(db_history_NN(:,Bdof)-interp1(time_dtb_ref,db_history_ref(:,Bdof),time_dtb_NN)),'r--')
        xlabel('Time'); ylabel('Error in Disp in $\Omega^B$');
    end
    subplot(3,2,1)
    title(strcat('DOF = ',num2str(Gdof)))
    if Save_Disp_opt(Gdof)
        if n==1
            saveas(gcf,strcat(Save_folder_name,'Disp.fig'))
            saveas(gcf,strcat(Save_folder_name,'Disp.png'))
        else
            saveas(gcf,strcat(Save_folder_name,'Disp_dof',num2str(Gdof),'.fig'))
            saveas(gcf,strcat(Save_folder_name,'Disp_dof',num2str(Gdof),'.png'))
        end        
    end

    figure(figVelNN); clf; hold on;
    if ~isempty(Adof)
        subplot(3,2,1)
        plot(time_dta_ref,va_history_ref(:,Adof),'k',time_dta,va_history(:,Adof),'b-.',time_dta_NN,va_history_NN(:,Adof),'r--')
        xlabel('Time'); ylabel('Vel in $\Omega^A$');
        legend(legendcell,'location','best');
        subplot(3,2,2)
        plot(time_dta,abs(va_history(:,Adof)-interp1(time_dta_ref,va_history_ref(:,Adof),time_dta)),'b-.')
        hold on;
        plot(time_dta_NN,abs(va_history_NN(:,Adof)-interp1(time_dta_ref,va_history_ref(:,Adof),time_dta_NN)),'r--')
        xlabel('Time'); ylabel('Error in Vel in $\Omega^A$');
    end
    if ~isempty(Adof) & ~isempty(Bdof)
        subplot(3,2,3)
        plot(time_dtb_ref,vb_history_ref(:,Bdof),'k',time_dtb,vb_history(:,Bdof),'b-.',time_dtb_NN,vb_history_NN(:,Bdof),'r--')
        xlabel('Time'); ylabel('Vel in $\Omega^B$');
        legend(legendcell,'location','best');
        subplot(3,2,4)
        plot(time_dtb,abs(vb_history(:,Bdof)-interp1(time_dtb_ref,vb_history_ref(:,Bdof),time_dtb)),'b-.')
        hold on;
        plot(time_dtb_NN,abs(vb_history_NN(:,Bdof)-interp1(time_dtb_ref,vb_history_ref(:,Bdof),time_dtb_NN)),'r--')
        xlabel('Time'); ylabel('Error in Vel in $\Omega^B$');
        subplot(3,2,[5,6])
        plot(time_dta,abs(va_history(:,Adof)-vb_history(1:mAB:end,Bdof)),'b-.', ...
             time_dta_NN,abs(va_history_NN(:,Adof)-vb_history_NN(1:mAB:end,Bdof)),'r--')
        xlabel('Time'); ylabel('Drift in Vel');
    elseif ~isempty(Bdof)
        subplot(3,2,1)
        plot(time_dtb_ref,vb_history_ref(:,Bdof),'k',time_dtb,vb_history(:,Bdof),'b-.',time_dtb_NN,vb_history_NN(:,Bdof),'r--')
        xlabel('Time'); ylabel('Vel in $\Omega^B$');
        legend(legendcell,'location','best');
        subplot(3,2,2)
        plot(time_dtb,abs(vb_history(:,Bdof)-interp1(time_dtb_ref,vb_history_ref(:,Bdof),time_dtb)),'b-.')
        hold on;
        plot(time_dtb_NN,abs(vb_history_NN(:,Bdof)-interp1(time_dtb_ref,vb_history_ref(:,Bdof),time_dtb_NN)),'r--')
        xlabel('Time'); ylabel('Error in Vel in $\Omega^B$');
    end
    subplot(3,2,1)
    title(strcat('DOF = ',num2str(Gdof)))
    if Save_Vel_opt(Gdof)
        if n==1
            saveas(gcf,strcat(Save_folder_name,'Vel.fig'))
            saveas(gcf,strcat(Save_folder_name,'Vel.png'))
        else
            saveas(gcf,strcat(Save_folder_name,'Vel_dof',num2str(Gdof),'.fig'))
            saveas(gcf,strcat(Save_folder_name,'Vel_dof',num2str(Gdof),'.png'))
        end        
    end

    figure(figAccNN); clf; hold on;
    if ~isempty(Adof)
        subplot(3,2,1)
        plot(time_dta_ref,aa_history_ref(:,Adof),'k',time_dta,aa_history(:,Adof),'b-.',time_dta_NN,aa_history_NN(:,Adof),'r--')
        xlabel('Time'); ylabel('Acc in $\Omega^A$');
        legend(legendcell,'location','best');
        subplot(3,2,2)
        plot(time_dta,abs(aa_history(:,Adof)-interp1(time_dta_ref,aa_history_ref(:,Adof),time_dta)),'b-.')
        hold on;
        plot(time_dta_NN,abs(aa_history_NN(:,Adof)-interp1(time_dta_ref,aa_history_ref(:,Adof),time_dta_NN)),'r--')
        xlabel('Time'); ylabel('Error in Acc in $\Omega^A$');
    end
    if ~isempty(Adof) & ~isempty(Bdof)
        subplot(3,2,3)
        plot(time_dtb_ref,ab_history_ref(:,Bdof),'k',time_dtb,ab_history(:,Bdof),'b-.',time_dtb_NN,ab_history_NN(:,Bdof),'r--')
        xlabel('Time'); ylabel('Acc in $\Omega^B$');
        legend(legendcell,'location','best');
        subplot(3,2,4)
        plot(time_dtb,abs(ab_history(:,Bdof)-interp1(time_dtb_ref,ab_history_ref(:,Bdof),time_dtb)),'b-.')
        hold on;
        plot(time_dtb_NN,abs(ab_history_NN(:,Bdof)-interp1(time_dtb_ref,ab_history_ref(:,Bdof),time_dtb_NN)),'r--')
        xlabel('Time'); ylabel('Error in Acc in $\Omega^B$');
        subplot(3,2,[5,6])
        plot(time_dta,abs(aa_history(:,Adof)-ab_history(1:mAB:end,Bdof)),'b-.', ...
             time_dta_NN,abs(aa_history_NN(:,Adof)-ab_history_NN(1:mAB:end,Bdof)),'r--')
        xlabel('Time'); ylabel('Drift in Acc');
    elseif ~isempty(Bdof)
        subplot(3,2,1)
        plot(time_dtb_ref,ab_history_ref(:,Bdof),'k',time_dtb,ab_history(:,Bdof),'b-.',time_dtb_NN,ab_history_NN(:,Bdof),'r--')
        xlabel('Time'); ylabel('Acc in $\Omega^B$');
        legend(legendcell,'location','best');
        subplot(3,2,2)
        plot(time_dtb,abs(ab_history(:,Bdof)-interp1(time_dtb_ref,ab_history_ref(:,Bdof),time_dtb)),'b-.')
        hold on;
        plot(time_dtb_NN,abs(ab_history_NN(:,Bdof)-interp1(time_dtb_ref,ab_history_ref(:,Bdof),time_dtb_NN)),'r--')
        xlabel('Time'); ylabel('Error in Acc in $\Omega^B$');
    end
    subplot(3,2,1)
    title(strcat('DOF = ',num2str(Gdof)))
    if Save_Acc_opt(Gdof)
        if n==1
            saveas(gcf,strcat(Save_folder_name,'Acc.fig'))
            saveas(gcf,strcat(Save_folder_name,'Acc.png'))
        else
            saveas(gcf,strcat(Save_folder_name,'Acc_dof',num2str(Gdof),'.fig'))
            saveas(gcf,strcat(Save_folder_name,'Acc_dof',num2str(Gdof),'.png'))
        end        
    end
    
    if Gdof~=n && pause_opt; pause; end
end