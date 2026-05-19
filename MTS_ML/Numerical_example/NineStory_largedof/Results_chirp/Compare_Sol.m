% error for 9-story building
clc; clear all; close all;

run('../../etc/defaultfont.m')

UTS_ref_file = 'Sol_TR_ref.mat';
MTS_ref_file = 'Sol_VC-TR_ref.mat';
UTS_file = 'Sol_TR.mat';
MTS_file = {'Sol_VC-TR_m10.mat','Sol_VCDC-TR_m10.mat'};
legendcell_MTS = {'VC-MTS','VCDC-MTS'};
ML_MTS_file = {'Sol_ML_MTS_L_order_m10.mat'};
legendcell_ML_MTS = {'ML-MTS-L-stiff-flex'};

%% Load data
load(UTS_ref_file)
load(MTS_ref_file)
load(UTS_file)
clear time_dta_MTS time_dtb_MTS time_lambda_MTS da_history_MTS va_history_MTS aa_history_MTS
clear db_history_MTS vb_history_MTS ab_history_MTS lambda_history_MTS ElapsedTime_MTS
for indMTS = 1:length(MTS_file)
    load(MTS_file{indMTS})
    time_dta_MTS(:,:,indMTS) = time_dta;
    time_dtb_MTS(:,:,indMTS) = time_dtb;
    if ~isempty(time_lambda)
        time_lambda_MTS(:,:,indMTS) = time_lambda;
    end
    da_history_MTS(:,:,indMTS) = da_history;
    va_history_MTS(:,:,indMTS) = va_history;
    aa_history_MTS(:,:,indMTS) = aa_history;
    db_history_MTS(:,:,indMTS) = db_history;
    vb_history_MTS(:,:,indMTS) = vb_history;
    ab_history_MTS(:,:,indMTS) = ab_history;
    if ~isempty(lambda_history)
        lambda_history_MTS(:,:,indMTS) = lambda_history;
    end
end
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
Diff_d = abs(d_UTS - (interp1(time_ref,d_ref,time_UTS,'linear','extrap')));
Diff_v = abs(v_UTS - (interp1(time_ref,v_ref,time_UTS,'linear','extrap')));
Diff_a = abs(a_UTS - (interp1(time_ref,a_ref,time_UTS,'linear','extrap')));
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
clear RelErr_MTS AvgErr_MTS Driftdisp_MTS
for indMTS = 1:length(MTS_file)
    Diff_da = abs(da_history_MTS(:,:,indMTS) - (interp1(time_ref,d_ref_a,time_dta_MTS(:,:,indMTS),'linear','extrap')));
    Diff_va = abs(va_history_MTS(:,:,indMTS) - (interp1(time_ref,v_ref_a,time_dta_MTS(:,:,indMTS),'linear','extrap')));
    Diff_aa = abs(aa_history_MTS(:,:,indMTS) - (interp1(time_ref,a_ref_a,time_dta_MTS(:,:,indMTS),'linear','extrap')));
    Diff_db = abs(db_history_MTS(:,:,indMTS) - (interp1(time_ref,d_ref_b,time_dtb_MTS(:,:,indMTS),'linear','extrap')));
    Diff_vb = abs(vb_history_MTS(:,:,indMTS) - (interp1(time_ref,v_ref_b,time_dtb_MTS(:,:,indMTS),'linear','extrap')));
    Diff_ab = abs(ab_history_MTS(:,:,indMTS) - (interp1(time_ref,a_ref_b,time_dtb_MTS(:,:,indMTS),'linear','extrap')));
    MaxErr = [max(Diff_da,[],'all'), max(Diff_va,[],'all'), max(Diff_aa,[],'all');
              max(Diff_db,[],'all'), max(Diff_vb,[],'all'), max(Diff_ab,[],'all')];
    AvgErr = [sum(Diff_da,'all'), sum(Diff_va,'all'), sum(Diff_aa,'all');
              sum(Diff_db,'all'), sum(Diff_vb,'all'), sum(Diff_ab,'all')];
    MaxErr_G = max(MaxErr);
    AvgErr_G = sum(AvgErr)/(numel(da_history_MTS(:,:,indMTS))+numel(db_history_MTS(:,:,indMTS)));
    RelErr_MTS(indMTS,:) = MaxErr_G./den*100;
    AvgErr_MTS(indMTS,:) = AvgErr_G./den*100;
    mAB = round((size(db_history_MTS(:,:,indMTS),1)-1)/(size(da_history_MTS(:,:,indMTS),1)-1));
    if indMTS == 1
        Driftdisp_MTS(indMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*da_history_MTS(:,:,indMTS)'+cb(Idoffree,doffreeB)*db_history_MTS(1:mAB:end,:,indMTS)')));
        Driftvel_MTS(indMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*va_history_MTS(:,:,indMTS)'+cb(Idoffree,doffreeB)*vb_history_MTS(1:mAB:end,:,indMTS)')));
        Driftacc_MTS(indMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*aa_history_MTS(:,:,indMTS)'+cb(Idoffree,doffreeB)*ab_history_MTS(1:mAB:end,:,indMTS)')));
    else
        Driftdisp_MTS(indMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*da_history_MTS(1:2:end,:,indMTS)'+cb(Idoffree,doffreeB)*db_history_MTS(1:2*mAB:end,:,indMTS)')));
        Driftvel_MTS(indMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*va_history_MTS(1:2:end,:,indMTS)'+cb(Idoffree,doffreeB)*vb_history_MTS(1:2*mAB:end,:,indMTS)')));
        Driftacc_MTS(indMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*aa_history_MTS(1:2:end,:,indMTS)'+cb(Idoffree,doffreeB)*ab_history_MTS(1:2*mAB:end,:,indMTS)')));
    end
end

% ML-MTS
clear RelErr_ML_MTS AvgErr_ML_MTS Driftdisp_ML_MTS
for indMLMTS = 1:length(ML_MTS_file)
    Diff_da = abs(da_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_a,time_dta_ML_MTS(:,:,indMLMTS),'linear','extrap')));
    Diff_va = abs(va_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_a,time_dta_ML_MTS(:,:,indMLMTS),'linear','extrap')));
    Diff_aa = abs(aa_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_a,time_dta_ML_MTS(:,:,indMLMTS),'linear','extrap')));
    Diff_db = abs(db_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_b,time_dtb_ML_MTS(:,:,indMLMTS),'linear','extrap')));
    Diff_vb = abs(vb_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_b,time_dtb_ML_MTS(:,:,indMLMTS),'linear','extrap')));
    Diff_ab = abs(ab_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_b,time_dtb_ML_MTS(:,:,indMLMTS),'linear','extrap')));
    MaxErr = [max(Diff_da,[],'all'), max(Diff_va,[],'all'), max(Diff_aa,[],'all');
              max(Diff_db,[],'all'), max(Diff_vb,[],'all'), max(Diff_ab,[],'all')];
    AvgErr = [sum(Diff_da,'all'), sum(Diff_va,'all'), sum(Diff_aa,'all');
              sum(Diff_db,'all'), sum(Diff_vb,'all'), sum(Diff_ab,'all')];
    MaxErr_G = max(MaxErr);
    AvgErr_G = sum(AvgErr)/(numel(da_history_ML_MTS(:,:,indMLMTS))+numel(db_history_ML_MTS(:,:,indMLMTS)));
    RelErr_ML_MTS(indMLMTS,:) = MaxErr_G./den*100;
    AvgErr_ML_MTS(indMLMTS,:) = AvgErr_G./den*100;
    mAB = round((size(db_history_ML_MTS(:,:,indMLMTS),1)-1)/(size(da_history_ML_MTS(:,:,indMLMTS),1)-1));
    Driftdisp_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*da_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*db_history_ML_MTS(1:mAB:end,:,indMLMTS)')));
    Driftvel_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*va_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*vb_history_ML_MTS(1:mAB:end,:,indMLMTS)')));
    Driftacc_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*aa_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*ab_history_ML_MTS(1:mAB:end,:,indMLMTS)')));
end

% Print
diary RelativeError.txt
Method = [{'UTS'}, legendcell_MTS, legendcell_ML_MTS]';
RelErr = [RelErr_UTS; RelErr_MTS; RelErr_ML_MTS];
AvgErr = [AvgErr_UTS; AvgErr_MTS; AvgErr_ML_MTS];
MaxDrift = [[Driftdisp_UTS; Driftdisp_MTS; Driftdisp_ML_MTS], ...
            [Driftvel_UTS; Driftvel_MTS; Driftvel_ML_MTS], ...
            [Driftacc_UTS; Driftacc_MTS; Driftacc_ML_MTS]]*1000;
T = table(Method,RelErr,AvgErr,MaxDrift);
T.Properties.VariableNames = {'Method','Rel. Max. Err. - d,v,a (\%)', 'Rel. Avg. Err. - d,v,a (\%)', 'Max. Drift - d,v,a (mm,s)'}
diary off
%% Relative Error - Lagrange multipliers
% denominator
den_L = max(abs(lambda_history_ref),[],'all')-min(abs(lambda_history_ref),[],'all');

% MTS
clear RelErr_L_MTS AvgErr_L_MTS
for indMTS = 1:length(MTS_file)
    Diff_L = abs(lambda_history_MTS(:,:,indMTS) - (interp1(time_lambda_ref,lambda_history_ref,time_lambda_MTS(:,:,indMTS))));
    MaxErr_L = max(Diff_L,[],'all');
    AvgErr_L = sum(Diff_L,'all')/numel(lambda_history_MTS(:,:,indMTS));
    RelErr_L_MTS(indMTS,:) = MaxErr_L./den_L*100;
    AvgErr_L_MTS(indMTS,:) = AvgErr_L./den_L*100;
end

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
Method = [legendcell_MTS, legendcell_ML_MTS{1:min(length(ML_MTS_file),2)}]';
RelErr_L = [RelErr_L_MTS; RelErr_L_ML_MTS];
AvgErr_L = [AvgErr_L_MTS; AvgErr_L_ML_MTS];
T = table(Method,RelErr_L,AvgErr_L);
T.Properties.VariableNames = {'Method','Rel. Max. Err. - L (\%)', 'Rel. Avg. Err. - L (\%)'}
diary off
%% Plot
scrsz = [80 80 550 400];
scrsz = [80 80 750 600];
legendcell = {'Reference','UTS','VC-MTS','VCDC-MTS','Proposed ML-MTS'};
legendcell_L = {'Reference','VC-MTS','VCDC-MTS','ML-MTS'};
%% Plot (2nd floor, 4th bay, x-dir) - Disp
node_pt_b = find(abs(nodesB(:,1)-27.432)<1e-4 & abs(nodesB(:,2)-9.4488)<1e-4);
ind = 3*node_pt_b-2;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind_b = find(tempp==1);
ind_I = find(cb(Idoffree,ind)==-1);
node_pt = find(abs(nodes(:,1)-27.432)<1e-4 & abs(nodes(:,2)-9.4488)<1e-4);
ind = 3*node_pt-2;
tempp = zeros(3*size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);


figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,d_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,d_UTS(:,ind_G)*1e3,'g:^','LineWidth',1.2,'MarkerIndices',675:900:3600,'MarkerSize',10); hold on;
plot(time_dtb_MTS(:,:,1),db_history_MTS(:,ind_b,1)*1e3,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_MTS(:,:,2),db_history_MTS(:,ind_b,2)*1e3,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,1),db_history_ML_MTS(:,ind_b,1)*1e3,'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
ylim([-50 50]);

yyaxis right
plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',675:900:3600,'MarkerSize',10); hold on;
plot(time_dtb_MTS(:,:,1),100*abs(db_history_MTS(:,ind_b,1)-interp1(time_ref,d_ref(:,ind_G),time_dtb_MTS(:,:,1)))/den(1),'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_MTS(:,:,2),100*abs(db_history_MTS(:,ind_b,2)-interp1(time_ref,d_ref(:,ind_G),time_dtb_MTS(:,:,2)))/den(1),'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,1),100*abs(db_history_ML_MTS(:,ind_b,1)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,1)))/den(1),'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',18)
ylim([0 60]);

legend(legendcell,'color','none','NumColumns',3,'fontsize',18,'IconColumnWidth',18); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',18)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';
saveas(gca,'figure/two_four_disp_x.png');
saveas(gca,'figure/two_four_disp_x.fig');

%% Plot (2nd floor, 4th bay, x-dir) - Lagrange multipliers
figure('Position',scrsz,'color','white');
% yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I)*1e-6,'k-','LineWidth',1.2); hold on;
plot(time_lambda_MTS(:,:,1),lambda_history_MTS(:,ind_I,1)*1e-6,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',150:150:600,'MarkerSize',10)
plot(time_lambda_MTS(:,:,2),lambda_history_MTS(:,ind_I,2)*1e-6,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',150:150:600,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),lambda_history_ML_MTS(:,ind_I,1)*1e-6,'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
xlabel('Time (sec)'); ylabel('Horizontal Lagrange multipliers (MN)')
ylim([-0.02 0.012]*100);
ylim([-0.6 0.7]);

% yyaxis right
% plot(time_lambda_MTS(:,:,1),100*abs(lambda_history_MTS(:,ind_I,1)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_MTS(:,:,1)))/den_L,'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',150:150:600,'MarkerSize',10)
% plot(time_lambda_ML_MTS(:,:,1),100*abs(lambda_history_ML_MTS(:,ind_I,1)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_ML_MTS(:,:,1)))/den_L,'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
% ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',18)
% ylim([0 0.8]*100);
xlim([0 time_lambda(end)])

legend(legendcell_L,'color','none','NumColumns',3,'fontsize',18,'IconColumnWidth',18); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',18)

% ax = gca;
% ax.YAxis(1).Color = 'k';
% ax.YAxis(2).Color = 'k';

saveas(gca,'figure/two_four_L_x.png');
saveas(gca,'figure/two_four_L_x.fig');

%% Plot (2nd floor, 4th bay, y-dir) - Disp
node_pt_b = find(abs(nodesB(:,1)-27.432)<1e-4 & abs(nodesB(:,2)-9.4488)<1e-4);
ind = 3*node_pt_b-1;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind_b = find(tempp==1);
ind_I = find(cb(Idoffree,ind)==-1);
node_pt = find(abs(nodes(:,1)-27.432)<1e-4 & abs(nodes(:,2)-9.4488)<1e-4);
ind = 3*node_pt-1;
tempp = zeros(3*size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);


figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,d_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
plot(time_UTS,d_UTS(:,ind_G)*1e3,'g:^','LineWidth',1.2,'MarkerIndices',675:900:3600,'MarkerSize',10); hold on;
plot(time_dtb_MTS(:,:,1),db_history_MTS(:,ind_b,1)*1e3,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_MTS(:,:,2),db_history_MTS(:,ind_b,2)*1e3,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,1),db_history_ML_MTS(:,ind_b,1)*1e3,'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
xlabel('Time (sec)'); ylabel('Vertical displacement (mm)')
ylim([-0.025 0.02]);

yyaxis right
plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',675:900:3600,'MarkerSize',10); hold on;
plot(time_dtb_MTS(:,:,1),100*abs(db_history_MTS(:,ind_b,1)-interp1(time_ref,d_ref(:,ind_G),time_dtb_MTS(:,:,1)))/den(1),'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_MTS(:,:,2),100*abs(db_history_MTS(:,ind_b,2)-interp1(time_ref,d_ref(:,ind_G),time_dtb_MTS(:,:,2)))/den(1),'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',900:900:3600,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,1),100*abs(db_history_ML_MTS(:,ind_b,1)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,1)))/den(1),'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',675:900:3600,'MarkerSize',10); hold on;
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',18)
ylim([0 0.04]);

legend(legendcell,'color','none','NumColumns',3,'fontsize',18,'IconColumnWidth',18); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',18)

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

% yyaxis left
% xmin = 15; xmax = 17;
% ymin = -0.01; ymax = 0.009;
% rectangle('position',[xmin ymin xmax-xmin ymax-ymin])
% plot([xmax,0.55*60+0.7], [ymin,-0.14],'k-', 'HandleVisibility', 'off')
% plot([xmax,0.55*60+0.7], [ymax,-0.02],'k-', 'HandleVisibility', 'off')
% axes('Position',[.55 .18 .3 .35])
% box on
% plot(time_ref,d_ref(:,ind_G)*1e3,'k-','LineWidth',1.2); hold on;
% plot(time_UTS,d_UTS(:,ind_G)*1e3,'g:^','LineWidth',1.2,'MarkerIndices',round(675/8):round(900/8):3600,'MarkerSize',10); hold on;
% plot(time_dtb_MTS(:,:,1),db_history_MTS(:,ind_b,1)*1e3,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',round(900/8):round(900/8):3600,'MarkerSize',10)
% plot(time_dtb_MTS(:,:,2),db_history_MTS(:,ind_b,2)*1e3,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',round(900/8):round(900/8):3600,'MarkerSize',10)
% plot(time_dtb_ML_MTS(:,:,1),db_history_ML_MTS(:,ind_b,1)*1e3,'--rs','LineWidth',1.2,'MarkerIndices',round(450/8):round(900/8):3600,'MarkerSize',10)
% xlim([xmin xmax]);
% ylim([ymin ymax]);
% set(gca,'xtick',[],'ytick',[])


saveas(gca,'figure/two_four_disp_y.png');
saveas(gca,'figure/two_four_disp_y.fig');



%% Plot (2nd floor, 4th bay, y-dir) - Lagrange multipliers
figure('Position',scrsz,'color','white');
% yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I)*1e-3,'k-','LineWidth',1.2); hold on;
plot(time_lambda_MTS(:,:,1),lambda_history_MTS(:,ind_I,1)*1e-3,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',150:150:600,'MarkerSize',10)
plot(time_lambda_MTS(:,:,2),lambda_history_MTS(:,ind_I,2)*1e-3,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',150:150:600,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),lambda_history_ML_MTS(:,ind_I,1)*1e-3,'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
xlabel('Time (sec)'); ylabel('Vertical Lagrange multipliers (kN)')
ylim([-5 7]);

set(gcf,'color','white');
set(gca,'fontsize',18)
% ylim([0 0.8]*100);
xlim([0 time_lambda(end)])

legend(legendcell_L,'color','none','NumColumns',2,'fontsize',18,'IconColumnWidth',18); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',18)

% ax = gca;
% ax.YAxis(1).Color = 'k';
% ax.YAxis(2).Color = 'k';

% xmin = 15; xmax = 17;
% ymin = -70; ymax = 80;
% rectangle('position',[xmin ymin xmax-xmin ymax-ymin])
% plot([xmax,0.59*60+0.6], [ymin,-96],'k-', 'HandleVisibility', 'off')
% plot([xmax,0.59*60+0.6], [ymax,-14],'k-', 'HandleVisibility', 'off')
% axes('Position',[.59 .15 .3 .33])
% box on
% plot(time_lambda_ref,lambda_history_ref(:,ind_I)*1e-3,'k-','LineWidth',1.2); hold on;
% plot(time_lambda_MTS(:,:,1),lambda_history_MTS(:,ind_I,1)*1e-3,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',15:15:600,'MarkerSize',10)
% plot(time_lambda_MTS(:,:,2),lambda_history_MTS(:,ind_I,2)*1e-3,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',15:15:600,'MarkerSize',10)
% plot(time_lambda_ML_MTS(:,:,1),lambda_history_ML_MTS(:,ind_I,1)*1e-3,'--rs','LineWidth',1.2,'MarkerIndices',45:90:3600,'MarkerSize',10)
% xlim([xmin xmax]);
% ylim([ymin ymax]);
% set(gca,'xtick',[],'ytick',[])



saveas(gca,'figure/two_four_L_y.png');
saveas(gca,'figure/two_four_L_y.fig');

%% Plot (2nd floor, 4th bay, theta-dir) - Lagrange multipliers
node_pt_b = find(abs(nodesB(:,1)-27.432)<1e-4 & abs(nodesB(:,2)-9.4488)<1e-4);
ind = 3*node_pt_b;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind_b = find(tempp==1);
ind_I = find(cb(Idoffree,ind)==-1);
node_pt = find(abs(nodes(:,1)-27.432)<1e-4 & abs(nodes(:,2)-9.4488)<1e-4);
ind = 3*node_pt;
tempp = zeros(3*size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);

figure('Position',scrsz,'color','white');
% yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I)*1e-6,'k-','LineWidth',1.2); hold on;
plot(time_lambda_MTS(:,:,1),lambda_history_MTS(:,ind_I,1)*1e-6,'-.o','LineWidth',1.2,'Color','#0080FF','MarkerIndices',150:150:600,'MarkerSize',10)
plot(time_lambda_MTS(:,:,2),lambda_history_MTS(:,ind_I,2)*1e-6,'-.v','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',150:150:600,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),lambda_history_ML_MTS(:,ind_I,1)*1e-6,'--rs','LineWidth',1.2,'MarkerIndices',450:900:3600,'MarkerSize',10)
xlabel('Time (sec)'); ylabel('Rotational Lagrange multipliers (MN-m)')
ylim([-1.3 1.4]);

set(gcf,'color','white');
set(gca,'fontsize',18)
% ylim([0 0.8]*100);
xlim([0 time_lambda(end)])

legend(legendcell_L,'color','none','NumColumns',3,'fontsize',18,'IconColumnWidth',18); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',18)

% ax = gca;
% ax.YAxis(1).Color = 'k';
% ax.YAxis(2).Color = 'k';

saveas(gca,'figure/two_four_L_theta.png');
saveas(gca,'figure/two_four_L_theta.fig');
