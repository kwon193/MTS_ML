% error for 9-story building
clc; clear all; close all;

UTS_ref_file = 'Sol_TR_ref.mat';
MTS_ref_file = 'Sol_VC-TR_ref.mat';
UTS_file = 'Sol_TR.mat';
MTS_file = 'Sol_VC-TR.mat';
ML_MTS_file = {'Sol_ML_MTS_L_order.mat','Sol_ML_MTS_L.mat','Sol_ML_MTS_d.mat','Sol_ML_MTS_v.mat','Sol_ML_MTS_a.mat','Sol_ML_MTS_x.mat'};
legendcell_ML_MTS = {'ML-MTS-L-stiff-flex', 'ML-MTS-L', 'ML-MTS-d', 'ML-MTS-v', 'ML-MTS-a', 'ML-MTS-x'};
ML_file = {'Sol_ML_d.mat','Sol_ML_v.mat','Sol_ML_a.mat'};
legendcell_ML = {'ML-d','ML-v','ML-a'};

%% Load data
load(UTS_ref_file)
load(MTS_ref_file)
load(UTS_file)
load(MTS_file)
clear time_dta_ML_MTS time_dtb_ML_MTS time_lambda_ML_MTS da_history_ML_MTS va_history_ML_MTS aa_history_ML_MTS
clear db_history_ML_MTS vb_history_ML_MTS ab_history_ML_MTS lambda_history_ML_MTS ElapsedTime_ML_MTS
for indMLMTS = 1:length(ML_MTS_file)
    load(ML_MTS_file{indMLMTS})
    time_dta_ML_MTS(:,:,indMLMTS) = time_dta_NN;
    time_dtb_ML_MTS(:,:,indMLMTS) = time_dtb_NN;
    if ~isempty(time_lambda_NN)
        time_lambda_ML_MTS(:,:,indMLMTS) = time_lambda_NN;
    end
    da_history_ML_MTS(:,:,indMLMTS) = da_history_NN;
    va_history_ML_MTS(:,:,indMLMTS) = va_history_NN;
    aa_history_ML_MTS(:,:,indMLMTS) = aa_history_NN;
    db_history_ML_MTS(:,:,indMLMTS) = db_history_NN;
    vb_history_ML_MTS(:,:,indMLMTS) = vb_history_NN;
    ab_history_ML_MTS(:,:,indMLMTS) = ab_history_NN;
    if ~isempty(lambda_history_NN)
        lambda_history_ML_MTS(:,:,indMLMTS) = lambda_history_NN;
    end
end
clear time_dt_ML d_history_ML v_history_ML a_history_ML
for indML = 1:length(ML_file)
    load(ML_file{indML})
    time_dt_ML(:,:,indML) = time_dt_NN;
    d_history_ML(:,:,indML) = d_history_NN;
    v_history_ML(:,:,indML) = v_history_NN;
    a_history_ML(:,:,indML) = a_history_NN;
end

%% Load geometry info
load("../Make_MK/FE2dB3-Beam-INP.mat");

%% Decomposition for UTS
S2WAdof = unique([3*S2WA-2 3*S2WA-1 3*S2WA]); S2WBdof = unique([3*S2WB-2 3*S2WB-1 3*S2WB]);
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));

d_ref_a = d_ref(:,S2WAdof); d_ref_b = d_ref(:,S2WBdof); 
v_ref_a = v_ref(:,S2WAdof); v_ref_b = v_ref(:,S2WBdof); 
a_ref_a = a_ref(:,S2WAdof); a_ref_b = a_ref(:,S2WBdof); 

%% Relative Error (a,v,d)
% denominator
den = [max(abs(d_ref),[],'all')-min(abs(d_ref),[],'all'), ...
       max(abs(v_ref),[],'all')-min(abs(v_ref),[],'all'), ...
       max(abs(a_ref),[],'all')-min(abs(a_ref),[],'all')];

% UTS
Diff_d = abs(d_UTS - (interp1(time_ref,d_ref,time_UTS)));
Diff_v = abs(v_UTS - (interp1(time_ref,v_ref,time_UTS)));
Diff_a = abs(a_UTS - (interp1(time_ref,a_ref,time_UTS)));
MaxErr = [max(Diff_d,[],'all'), max(Diff_v,[],'all'), max(Diff_a,[],'all')];
AvgErr = [sum(Diff_d,'all'), sum(Diff_v,'all'), sum(Diff_a,'all')];
MaxErr_G = MaxErr;
AvgErr_G = AvgErr/(numel(d_UTS));
RelErr_UTS = MaxErr_G./den*100;
AvgErr_UTS = AvgErr_G./den*100;
Driftdisp_UTS = 0;
Driftvel_UTS = 0;
Driftacc_UTS = 0;

% MTS
Diff_da = abs(da_history - (interp1(time_ref,d_ref_a,time_dta)));
Diff_va = abs(va_history - (interp1(time_ref,v_ref_a,time_dta)));
Diff_aa = abs(aa_history - (interp1(time_ref,a_ref_a,time_dta)));
Diff_db = abs(db_history - (interp1(time_ref,d_ref_b,time_dtb)));
Diff_vb = abs(vb_history - (interp1(time_ref,v_ref_b,time_dtb)));
Diff_ab = abs(ab_history - (interp1(time_ref,a_ref_b,time_dtb)));
MaxErr = [max(Diff_da,[],'all'), max(Diff_va,[],'all'), max(Diff_aa,[],'all');
          max(Diff_db,[],'all'), max(Diff_vb,[],'all'), max(Diff_ab,[],'all')];
AvgErr = [sum(Diff_da,'all'), sum(Diff_va,'all'), sum(Diff_aa,'all');
          sum(Diff_db,'all'), sum(Diff_vb,'all'), sum(Diff_ab,'all')];
MaxErr_G = max(MaxErr);
AvgErr_G = sum(AvgErr)/(numel(da_history)+numel(db_history));
RelErr_MTS = MaxErr_G./den*100;
AvgErr_MTS = AvgErr_G./den*100;
mAB = round((size(db_history,1)-1)/(size(da_history,1)-1));
Driftdisp_MTS=max(max(abs(ca(Idoffree,doffreeA)*da_history'+cb(Idoffree,doffreeB)*db_history(1:mAB:end,:)')))*100;
Driftvel_MTS=max(max(abs(ca(Idoffree,doffreeA)*va_history'+cb(Idoffree,doffreeB)*vb_history(1:mAB:end,:)')))*100;
Driftacc_MTS=max(max(abs(ca(Idoffree,doffreeA)*aa_history'+cb(Idoffree,doffreeB)*ab_history(1:mAB:end,:)')))*100;

% ML-MTS
clear RelErr_ML_MTS AvgErr_ML_MTS Driftdisp_ML_MTS
for indMLMTS = 1:length(ML_MTS_file)
    Diff_da = abs(da_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_a,time_dta_ML_MTS(:,:,indMLMTS))));
    Diff_va = abs(va_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_a,time_dta_ML_MTS(:,:,indMLMTS))));
    Diff_aa = abs(aa_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_a,time_dta_ML_MTS(:,:,indMLMTS))));
    Diff_db = abs(db_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_b,time_dtb_ML_MTS(:,:,indMLMTS))));
    Diff_vb = abs(vb_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_b,time_dtb_ML_MTS(:,:,indMLMTS))));
    Diff_ab = abs(ab_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_b,time_dtb_ML_MTS(:,:,indMLMTS))));
    MaxErr = [max(Diff_da,[],'all'), max(Diff_va,[],'all'), max(Diff_aa,[],'all');
              max(Diff_db,[],'all'), max(Diff_vb,[],'all'), max(Diff_ab,[],'all')];
    AvgErr = [sum(Diff_da,'all'), sum(Diff_va,'all'), sum(Diff_aa,'all');
              sum(Diff_db,'all'), sum(Diff_vb,'all'), sum(Diff_ab,'all')];
    MaxErr_G = max(MaxErr);
    AvgErr_G = sum(AvgErr)/(numel(da_history_ML_MTS(:,:,indMLMTS))+numel(db_history_ML_MTS(:,:,indMLMTS)));
    RelErr_ML_MTS(indMLMTS,:) = MaxErr_G./den*100;
    AvgErr_ML_MTS(indMLMTS,:) = AvgErr_G./den*100;
    mAB = round((size(db_history_ML_MTS(:,:,indMLMTS),1)-1)/(size(da_history_ML_MTS(:,:,indMLMTS),1)-1));
    Driftdisp_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*da_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*db_history_ML_MTS(1:mAB:end,:,indMLMTS)')))*100;
    Driftvel_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*va_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*vb_history_ML_MTS(1:mAB:end,:,indMLMTS)')))*100;
    Driftacc_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*aa_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*ab_history_ML_MTS(1:mAB:end,:,indMLMTS)')))*100;
end

% ML
clear RelErr_ML AvgErr_ML Driftdisp_ML
for indML = 1:length(ML_file)
    Diff_d = abs(d_history_ML(:,:,indML) - (interp1(time_ref,d_ref,time_dt_ML(:,:,indML))));
    Diff_v = abs(v_history_ML(:,:,indML) - (interp1(time_ref,v_ref,time_dt_ML(:,:,indML))));
    Diff_a = abs(a_history_ML(:,:,indML) - (interp1(time_ref,a_ref,time_dt_ML(:,:,indML))));
    MaxErr = [max(Diff_d,[],'all'), max(Diff_v,[],'all'), max(Diff_a,[],'all');];
    AvgErr = [sum(Diff_d,'all'), sum(Diff_v,'all'), sum(Diff_a,'all')];
    MaxErr_G = MaxErr;
    AvgErr_G = AvgErr/numel(d_history_ML(:,:,indML));
    RelErr_ML(indML,:) = MaxErr_G./den*100;
    AvgErr_ML(indML,:) = AvgErr_G./den*100;
    Driftdisp_ML(indML,:)=0;
    Driftvel_ML(indML,:)=0;
    Driftacc_ML(indML,:)=0;
end

% Print
diary RelativeError.txt
Method = [{'UTS','MTS'}, legendcell_ML_MTS, legendcell_ML]';
RelErr = [RelErr_UTS; RelErr_MTS; RelErr_ML_MTS; RelErr_ML];
AvgErr = [AvgErr_UTS; AvgErr_MTS; AvgErr_ML_MTS; AvgErr_ML];
MaxDrift = [[Driftdisp_UTS; Driftdisp_MTS; Driftdisp_ML_MTS; Driftdisp_ML], ...
            [Driftvel_UTS; Driftvel_MTS; Driftvel_ML_MTS; Driftvel_ML], ...
            [Driftacc_UTS; Driftacc_MTS; Driftacc_ML_MTS; Driftacc_ML]]*100;
T = table(Method,RelErr,AvgErr,MaxDrift);
T.Properties.VariableNames = {'Method','Rel. Max. Err. - d,v,a (\%)', 'Rel. Avg. Err. - d,v,a (\%)', 'Max. Drift - d,v,a (mm,s)'}
diary off
%% Relative Error - Lagrange multipliers
% denominator
den_L = max(abs(lambda_history_ref),[],'all')-min(abs(lambda_history_ref),[],'all');

% MTS
Diff_L = abs(lambda_history - (interp1(time_lambda_ref,lambda_history_ref,time_lambda)));
MaxErr_L = max(Diff_L,[],'all');
AvgErr_L = sum(Diff_L,'all')/numel(lambda_history);
RelErr_L_MTS = MaxErr_L./den_L*100;
AvgErr_L_MTS = AvgErr_L./den_L*100;

% ML-MTS
clear RelErr_L_ML_MTS AvgErr_L_ML_MTS
for indMLMTS = 1:min(length(ML_MTS_file),2)
    Diff_L = abs(lambda_history_ML_MTS(:,:,indMLMTS) - (interp1(time_lambda_ref,lambda_history_ref,time_lambda_ML_MTS(:,:,indMLMTS))));
    MaxErr_L = max(Diff_L,[],'all');
    AvgErr_L = sum(Diff_L,'all')/numel(lambda_history_ML_MTS(:,:,indMLMTS));
    RelErr_L_ML_MTS(indMLMTS,:) = MaxErr_L./den_L*100;
    AvgErr_L_ML_MTS(indMLMTS,:) = AvgErr_L./den_L*100;    
end

% Print
diary RelativeError.txt
Method = [{'MTS'}, legendcell_ML_MTS{1:min(length(ML_MTS_file),2)}]';
RelErr_L = [RelErr_L_MTS; RelErr_L_ML_MTS];
AvgErr_L = [AvgErr_L_MTS; AvgErr_L_ML_MTS];
T = table(Method,RelErr_L,AvgErr_L);
T.Properties.VariableNames = {'Method','Rel. Max. Err. - L (\%)', 'Rel. Avg. Err. - L (\%)'}
diary off
%% Plot (2nd floor, 4th bay, x-dir) - Disp
node_pt_b = find(abs(nodesB(:,1)-27.432)<1e-4 & abs(nodesB(:,2)-9.4488)<1e-4);
ind = 3*node_pt_b-2;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind_b = find(tempp==1);
ind_I = find(cb(Idoffree,ind)==-1);
node_pt = find(abs(nodes(:,1)-27.432)<1e-4 & abs(nodes(:,2)-9.4488)<1e-4);
ind = 3*node_pt-2;
tempp = zeros(3*size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);


scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,d_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,d_UTS(:,ind_G)*1e3,'g-.','LineWidth',1.2); hold on;
plot(time_dtb,db_history(:,ind_b)*1e3,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:length(ML_MTS_file)
    plot(time_dtb_ML_MTS(:,:,indMLMTS),db_history_ML_MTS(:,ind_b,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),d_history_ML(:,ind_G,indML)*1e3,'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
ylim([-0.08 0.05]*2000);

yyaxis right
plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,100*abs(db_history(:,ind_b)-interp1(time_ref,d_ref(:,ind_G),time_dtb))/den(1),'b-.','LineWidth',1.2)
for indMLMTS = 1:length(ML_MTS_file)    
    plot(time_dtb_ML_MTS(:,:,indMLMTS),100*abs(db_history_ML_MTS(:,ind_b,indMLMTS)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,indMLMTS)))/den(1),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),100*abs(d_history_ML(:,ind_G,indML)-interp1(time_ref,d_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(1),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*1000);

legendcell = [{'Reference','UTS','MTS'}, legendcell_ML_MTS, legendcell_ML];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';
saveas(gca,'figure/two_four_disp_x.png');
saveas(gca,'figure/two_four_disp_x.fig');
%% Plot (2nd floor, 4th bay) - Vel
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,v_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,v_UTS(:,ind_G)*1e3,'g-.','LineWidth',1.2); hold on;
plot(time_dtb,vb_history(:,ind_b)*1e3,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:length(ML_MTS_file)
    plot(time_dtb_ML_MTS(:,:,indMLMTS),vb_history_ML_MTS(:,ind_b,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),v_history_ML(:,ind_G,indML)*1e3,'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
xlabel('Time (sec)'); ylabel('Horizontal velocity (mm/s)')
ylim([-0.08 0.05]*10000);

yyaxis right
plot(time_UTS,100*abs(v_UTS(:,ind_G)-interp1(time_ref,v_ref(:,ind_G),time_UTS))/den(2),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,100*abs(vb_history(:,ind_b)-interp1(time_ref,v_ref(:,ind_G),time_dtb))/den(2),'b-.','LineWidth',1.2)
for indMLMTS = 1:length(ML_MTS_file)    
    plot(time_dtb_ML_MTS(:,:,indMLMTS),100*abs(vb_history_ML_MTS(:,ind_b,indMLMTS)-interp1(time_ref,v_ref(:,ind_G),time_dtb_ML_MTS(:,:,indMLMTS)))/den(2),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),100*abs(v_history_ML(:,ind_G,indML)-interp1(time_ref,v_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(2),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*1000);

legendcell = [{'Reference','UTS','MTS'}, legendcell_ML_MTS, legendcell_ML];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/two_four_vel_x.png');
saveas(gca,'figure/two_four_vel_x.fig');
%% Plot (2nd floor, 4th bay) - Acc
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,a_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,a_UTS(:,ind_G)*1e3,'g-.','LineWidth',1.2); hold on;
plot(time_dtb,ab_history(:,ind_b)*1e3,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:length(ML_MTS_file)
    plot(time_dtb_ML_MTS(:,:,indMLMTS),ab_history_ML_MTS(:,ind_b,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),a_history_ML(:,ind_G,indML)*1e3,'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
xlabel('Time (sec)'); ylabel('Horizontal acceleration (mm/s$^2$)')
ylim([-0.08 0.04]*100000);

yyaxis right
plot(time_UTS,100*abs(a_UTS(:,ind_G)-interp1(time_ref,a_ref(:,ind_G),time_UTS))/den(3),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,100*abs(ab_history(:,ind_b)-interp1(time_ref,a_ref(:,ind_G),time_dtb))/den(3),'b-.','LineWidth',1.2)
for indMLMTS = 1:length(ML_MTS_file)    
    plot(time_dtb_ML_MTS(:,:,indMLMTS),100*abs(ab_history_ML_MTS(:,ind_b,indMLMTS)-interp1(time_ref,a_ref(:,ind_G),time_dtb_ML_MTS(:,:,indMLMTS)))/den(3),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),100*abs(a_history_ML(:,ind_G,indML)-interp1(time_ref,a_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(3),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*2000);

legendcell = [{'Reference','UTS','MTS'}, legendcell_ML_MTS, legendcell_ML];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/two_four_acc_x.png');
saveas(gca,'figure/two_four_acc_x.fig');
%% Plot (2nd floor, 4th bay) - Lagrange multipliers
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I)*1e-6,'k-','LineWidth',1.2); hold on;
plot(time_lambda,lambda_history(:,ind_I)*1e-6,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:min(length(ML_MTS_file),2)
    plot(time_lambda_ML_MTS(:,:,indMLMTS),lambda_history_ML_MTS(:,ind_I,indMLMTS)*1e-6,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
xlabel('Time (sec)'); ylabel('Horizontal Lagrange multipliers (MN)')
ylim([-0.02 0.012]*100);

yyaxis right
plot(time_lambda,100*abs(lambda_history(:,ind_I)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda))/den_L,'b-.','LineWidth',1.2)
for indMLMTS = 1:min(length(ML_MTS_file),2)
    plot(time_lambda_ML_MTS(:,:,indMLMTS),100*abs(lambda_history_ML_MTS(:,ind_I,indMLMTS)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_ML_MTS(:,:,indMLMTS)))/den_L,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.8]*100);
xlim([0 time_lambda(end)])

legendcell = [{'Reference','MTS'}, legendcell_ML_MTS(1:min(length(ML_MTS_file),2))];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/two_four_L_x.png');
saveas(gca,'figure/two_four_L_x.fig');
%% Plot (9th floor, 3rd bay, x-dir) - Disp
node_pt_a = find(abs(nodesA(:,1)-18.288)<1e-4 & abs(nodesA(:,2)-37.1856)<1e-4);
ind = 3*node_pt_a-2;
tempp = zeros(3*size(nodesA,1),1); tempp(ind) = 1; tempp(dofspecA) = []; ind_a = find(tempp==1);
node_pt = find(abs(nodes(:,1)-18.288)<1e-4 & abs(nodes(:,2)-37.1856)<1e-4);
ind = 3*node_pt-2;
tempp = zeros(3*size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);

scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,d_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,d_UTS(:,ind_G)*1e3,'g-.','LineWidth',1.2); hold on;
plot(time_dta,da_history(:,ind_a)*1e3,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:length(ML_MTS_file)
    plot(time_dta_ML_MTS(:,:,indMLMTS),da_history_ML_MTS(:,ind_a,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),d_history_ML(:,ind_G,indML)*1e3,'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
ylim([-0.08 0.05]*5000);

yyaxis right
plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dta,100*abs(da_history(:,ind_a)-interp1(time_ref,d_ref(:,ind_G),time_dta))/den(1),'b-.','LineWidth',1.2)
for indMLMTS = 1:length(ML_MTS_file)    
    plot(time_dta_ML_MTS(:,:,indMLMTS),100*abs(da_history_ML_MTS(:,ind_a,indMLMTS)-interp1(time_ref,d_ref(:,ind_G),time_dta_ML_MTS(:,:,indMLMTS)))/den(1),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),100*abs(d_history_ML(:,ind_G,indML)-interp1(time_ref,d_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(1),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*2000);

legendcell = [{'Reference','UTS','MTS'}, legendcell_ML_MTS, legendcell_ML];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/nine_three_disp_x.png');
saveas(gca,'figure/nine_three_disp_x.fig');
%% Plot (9th floor, 3rd bay) - Vel
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,v_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,v_UTS(:,ind_G)*1e3,'g-.','LineWidth',1.2); hold on;
plot(time_dta,va_history(:,ind_a)*1e3,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:length(ML_MTS_file)
    plot(time_dta_ML_MTS(:,:,indMLMTS),va_history_ML_MTS(:,ind_a,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),v_history_ML(:,ind_G,indML)*1e3,'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
xlabel('Time (sec)'); ylabel('Horizontal velocity (mm/s)')
ylim([-0.08 0.05]*20000);

yyaxis right
plot(time_UTS,100*abs(v_UTS(:,ind_G)-interp1(time_ref,v_ref(:,ind_G),time_UTS))/den(2),'g-.','LineWidth',1.2); hold on;
plot(time_dta,100*abs(va_history(:,ind_a)-interp1(time_ref,v_ref(:,ind_G),time_dta))/den(2),'b-.','LineWidth',1.2)
for indMLMTS = 1:length(ML_MTS_file)    
    plot(time_dta_ML_MTS(:,:,indMLMTS),100*abs(va_history_ML_MTS(:,ind_a,indMLMTS)-interp1(time_ref,v_ref(:,ind_G),time_dta_ML_MTS(:,:,indMLMTS)))/den(2),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),100*abs(v_history_ML(:,ind_G,indML)-interp1(time_ref,v_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(2),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*2000);

legendcell = [{'Reference','UTS','MTS'}, legendcell_ML_MTS, legendcell_ML];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/nine_three_vel_x.png');
saveas(gca,'figure/nine_three_vel_x.fig');
%% Plot (9th floor, 3rd bay) - Acc
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,a_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,a_UTS(:,ind_G)*1e3,'g-.','LineWidth',1.2); hold on;
plot(time_dta,aa_history(:,ind_a)*1e3,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:length(ML_MTS_file)
    plot(time_dta_ML_MTS(:,:,indMLMTS),aa_history_ML_MTS(:,ind_a,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),a_history_ML(:,ind_G,indML)*1e3,'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
xlabel('Time (sec)'); ylabel('Horizontal acceleration (mm/s$^2$)')
ylim([-0.08 0.04]*150000);

yyaxis right
plot(time_UTS,100*abs(a_UTS(:,ind_G)-interp1(time_ref,a_ref(:,ind_G),time_UTS))/den(3),'g-.','LineWidth',1.2); hold on;
plot(time_dta,100*abs(aa_history(:,ind_a)-interp1(time_ref,a_ref(:,ind_G),time_dta))/den(3),'b-.','LineWidth',1.2)
for indMLMTS = 1:length(ML_MTS_file)    
    plot(time_dta_ML_MTS(:,:,indMLMTS),100*abs(aa_history_ML_MTS(:,ind_a,indMLMTS)-interp1(time_ref,a_ref(:,ind_G),time_dta_ML_MTS(:,:,indMLMTS)))/den(3),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
for indML = 1:length(ML_file)
    plot(time_dt_ML(:,:,indML),100*abs(a_history_ML(:,ind_G,indML)-interp1(time_ref,a_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(3),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*3000);

legendcell = [{'Reference','UTS','MTS'}, legendcell_ML_MTS, legendcell_ML];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/nine_three_acc_x.png');
saveas(gca,'figure/nine_three_acc_x.fig');
%% Plot (1st floor, 5th bay, y-dir) - Disp
node_pt_a = find(abs(nodesA(:,1)-36.576)<1e-4 & abs(nodesA(:,2)-5.4864)<1e-4);
ind = 3*node_pt_a-1;
tempp = zeros(3*size(nodesA,1),1); tempp(ind) = 1; tempp(dofspecA) = []; ind_a = find(tempp==1);
node_pt_b = find(abs(nodesB(:,1)-36.576)<1e-4 & abs(nodesB(:,2)-5.4864)<1e-4);
ind = 3*node_pt_b-1;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind_b = find(tempp==1);
ind_I = find(cb(Idoffree,ind)==-1);
node_pt = find(abs(nodes(:,1)-36.576)<1e-4 & abs(nodes(:,2)-5.4864)<1e-4);
ind = 3*node_pt-1;
tempp = zeros(3*size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);


scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');
plot(time_ref,d_ref_a(:,ind_a)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_dta,da_history(:,ind_a)*1e3,'b--.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:min(length(ML_MTS_file),2)
    plot(time_dta_ML_MTS(:,:,indMLMTS),da_history_ML_MTS(:,ind_a,indMLMTS)*1e3,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
plot(time_dtb,db_history(:,ind_b)*1e3,'b:','LineWidth',1.2)
for indMLMTS = 1:min(length(ML_MTS_file),2)
    plot(time_dtb_ML_MTS(:,:,indMLMTS),db_history_ML_MTS(:,ind_b,indMLMTS)*1e3,':','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
% ylim([-0.08 0.05]*20);
% ylim([-0.08 0.05]*2000);

legendcell = [{'Reference','MTS'}, legendcell_ML_MTS(1:min(length(ML_MTS_file),2))];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

saveas(gca,'figure/one_five_disp_y.png');
saveas(gca,'figure/one_five_disp_y.fig');

%% Plot (1st floor, 5th bay, y-dir) - Lagrange multipliers
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I)*1e-6,'k-','LineWidth',1.2); hold on;
plot(time_lambda,lambda_history(:,ind_I)*1e-6,'b-.','LineWidth',1.2)
color_order = lines(length(ML_MTS_file)+length(ML_file));
for indMLMTS = 1:min(length(ML_MTS_file),2)
    plot(time_lambda_ML_MTS(:,:,indMLMTS),lambda_history_ML_MTS(:,ind_I,indMLMTS)*1e-6,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
xlabel('Time (sec)'); ylabel('Horizontal Lagrange multipliers (MN)')
ylim([-0.02 0.012]*100);

yyaxis right
plot(time_lambda,100*abs(lambda_history(:,ind_I)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda))/den_L,'b-.','LineWidth',1.2)
for indMLMTS = 1:min(length(ML_MTS_file),2)
    plot(time_lambda_ML_MTS(:,:,indMLMTS),100*abs(lambda_history_ML_MTS(:,ind_I,indMLMTS)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_ML_MTS(:,:,indMLMTS)))/den_L,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
end
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.8]*100);
xlim([0 time_lambda(end)])

legendcell = [{'Reference','MTS'}, legendcell_ML_MTS(1:min(length(ML_MTS_file),2))];
legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

saveas(gca,'figure/one_five_L_y.png');
saveas(gca,'figure/one_five_L_y.fig');