% error for 3DOF
clc; clear all; close all;

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

UTS_ref_file = 'Sol_TR_ref.mat';
MTS_ref_file = 'Sol_VC-TR_ref.mat';
UTS_file = 'Sol_TR.mat';
MTS_file = 'Sol_VC-TR.mat';
ML_MTS_file = {'Sol_ML_MTS_L_3sub_Network_LSTM.mat', 'Sol_ML_MTS_L_order_3sub_Network_LSTM.mat'};
legendcell_ML_MTS = {'Vanilla ML-MTS','Proposed ML-MTS'};
ML_file = {};
legendcell_ML = {};

ylim_d = [-0.07 0.05;
          -0.2 0.1;
          -0.5 0.2];
ylim_Ed = [0 30;
           0 30;
           0 70];
ylim_L = [-0.3 0.2;
          -0.22 0.13];
ylim_EL = [0 50;
           0 30];

legendcell_L = {'Reference','MTS','ML-MTS'};
legendcell_node1 = {'Reference','UTS','MTS','ML-MTS'};


%% Load data
load(UTS_ref_file)
load(MTS_ref_file)
load(UTS_file)
load(MTS_file)
if ~isempty(ML_MTS_file)
    clear time_dta_ML_MTS time_dtb_ML_MTS time_dtc_ML_MTS time_lambda_ML_MTS da_history_ML_MTS va_history_ML_MTS aa_history_ML_MTS
    clear db_history_ML_MTS vb_history_ML_MTS ab_history_ML_MTS dc_history_ML_MTS vc_history_ML_MTS ac_history_ML_MTS lambda_history_ML_MTS ElapsedTime_ML_MTS
    for indMLMTS = 1:length(ML_MTS_file)
        load(ML_MTS_file{indMLMTS})
        time_dta_ML_MTS(:,:,indMLMTS) = time_dta_NN;
        time_dtb_ML_MTS(:,:,indMLMTS) = time_dtb_NN;
        time_dtc_ML_MTS(:,:,indMLMTS) = time_dtc_NN;
        if ~isempty(time_lambda_NN)
            time_lambda_ML_MTS(:,:,indMLMTS) = time_lambda_NN;
        end
        da_history_ML_MTS(:,:,indMLMTS) = da_history_NN;
        va_history_ML_MTS(:,:,indMLMTS) = va_history_NN;
        aa_history_ML_MTS(:,:,indMLMTS) = aa_history_NN;
        db_history_ML_MTS(:,:,indMLMTS) = db_history_NN;
        vb_history_ML_MTS(:,:,indMLMTS) = vb_history_NN;
        ab_history_ML_MTS(:,:,indMLMTS) = ab_history_NN;
        dc_history_ML_MTS(:,:,indMLMTS) = dc_history_NN;
        vc_history_ML_MTS(:,:,indMLMTS) = vc_history_NN;
        ac_history_ML_MTS(:,:,indMLMTS) = ac_history_NN;
        if ~isempty(lambda_history_NN)
            lambda_history_ML_MTS(:,:,indMLMTS) = lambda_history_NN;
        end
    end
end
if ~isempty(ML_file)
    clear time_dt_ML d_history_ML v_history_ML a_history_ML
    for indML = 1:length(ML_file)
        load(ML_file{indML})
        time_dt_ML(:,:,indML) = time_dt_NN;
        d_history_ML(:,:,indML) = d_history_NN;
        v_history_ML(:,:,indML) = v_history_NN;
        a_history_ML(:,:,indML) = a_history_NN;
    end
end
%% Load geometry info
load("../Make_MK/ThreeDOF-MCK_sub.mat");

%% Decomposition for UTS
S2WAdof = S2WA; S2WBdof = S2WB; S2WCdof = S2WC;
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WCdof) = 1; S2WCdof = find(temp(doffree));

d_ref_a = d_ref(:,S2WAdof); d_ref_b = d_ref(:,S2WBdof); d_ref_c = d_ref(:,S2WCdof); 
v_ref_a = v_ref(:,S2WAdof); v_ref_b = v_ref(:,S2WBdof); v_ref_c = v_ref(:,S2WCdof);
a_ref_a = a_ref(:,S2WAdof); a_ref_b = a_ref(:,S2WBdof); a_ref_c = a_ref(:,S2WCdof);

%% Relative Error (a,v,d)
% denominator
den = [max(abs(d_ref),[],'all')-min(abs(d_ref),[],'all'), ...
       max(abs(v_ref),[],'all')-min(abs(v_ref),[],'all'), ...
       max(abs(a_ref),[],'all')-min(abs(a_ref),[],'all')];

%% Relative Error - Lagrange multipliers
% denominator
den_L = max(abs(lambda_history_ref),[],'all')-min(abs(lambda_history_ref),[],'all');
%% Plot
scrsz = [80 80 550 450];
legendcell = {'Reference','VC-MTS','Vanilla ML-MTS','Proposed ML-MTS'};
legendcell_L = {'Reference','VC-MTS','ML-MTS'};
%% lambda 1
ind_I = 2; inode = 2;
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I),'k-','LineWidth',1.2); hold on;
plot(time_lambda,lambda_history(:,ind_I),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),lambda_history_ML_MTS(:,ind_I,1),'r--s','LineWidth',1.2,'MarkerIndices',125:250:1000,'MarkerSize',10)
xlabel('Time'); ylabel('Lagrange multipliers at node 1');
ylim(ylim_L(inode,:));
yyaxis right
plot(time_lambda,100*abs(lambda_history(:,ind_I)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda))/den_L,'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),100*abs(lambda_history_ML_MTS(:,ind_I,1)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_ML_MTS(:,:,1)))/den_L,'rs--','LineWidth',1.2,'MarkerIndices',125:250:1000,'MarkerSize',10)
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim(ylim_EL(inode,:)); 
xlim([0 time_lambda(end)])
legend(legendcell_L,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;        ax.YAxis(1).Color = 'k';        ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_1_L.png'));
saveas(gca,strcat('figure/node_1_L.fig'));

%% lambda 2
ind_I = 1; inode = 1;
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_lambda_ref,lambda_history_ref(:,ind_I),'k-','LineWidth',1.2); hold on;
plot(time_lambda,lambda_history(:,ind_I),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),lambda_history_ML_MTS(:,ind_I,1),'rs--','LineWidth',1.2,'MarkerIndices',125:250:1000,'MarkerSize',10)
xlabel('Time'); ylabel('Lagrange multipliers at node 2');
ylim(ylim_L(inode,:));
yyaxis right
plot(time_lambda,100*abs(lambda_history(:,ind_I)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda))/den_L,'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_lambda_ML_MTS(:,:,1),100*abs(lambda_history_ML_MTS(:,ind_I,1)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_ML_MTS(:,:,1)))/den_L,'rs--','LineWidth',1.2,'MarkerIndices',125:250:1000,'MarkerSize',10)
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim(ylim_EL(inode,:)); 
xlim([0 time_lambda(end)])
legend(legendcell_L,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca;        ax.YAxis(1).Color = 'k';        ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_2_L.png'));
saveas(gca,strcat('figure/node_2_L.fig'));

%% Disp 1
inode = 3; ind_G = 3; ind_a = 2;
figure('Position',scrsz,'color','white'); yyaxis left
plot(time_ref,d_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
% plot(time_UTS,d_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
plot(time_dta,da_history(:,ind_a),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,1),da_history_ML_MTS(:,ind_a,1),'g:^','LineWidth',1.2,'MarkerIndices',38:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,2),da_history_ML_MTS(:,ind_a,2),'r--s','LineWidth',1.2,'MarkerIndices',25:50:200,'MarkerSize',10)
xlabel('Time'); ylabel(strcat('Displacement at node 1'));
ylim(ylim_d(inode,:));
    
yyaxis right
% plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dta,100*abs(da_history(:,ind_a)-interp1(time_ref,d_ref(:,ind_G),time_dta))/den(1),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10); hold on;
plot(time_dta_ML_MTS(:,:,1),100*abs(da_history_ML_MTS(:,ind_a,1)-interp1(time_ref,d_ref(:,ind_G),time_dta_ML_MTS(:,:,1)))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',38:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,2),100*abs(da_history_ML_MTS(:,ind_a,2)-interp1(time_ref,d_ref(:,ind_G),time_dta_ML_MTS(:,:,2)))/den(1),'r--s','LineWidth',1.2,'MarkerIndices',25:50:200,'MarkerSize',10)
ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
ylim(ylim_Ed(inode,:));

legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_1_disp.png'));
saveas(gca,strcat('figure/node_1_disp.fig'));

%% Vel 1
inode = 3; ind_G = 3; ind_a = 2;
figure('Position',scrsz,'color','white'); yyaxis left
plot(time_ref,v_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
% plot(time_UTS,v_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
plot(time_dta,va_history(:,ind_a),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,1),va_history_ML_MTS(:,ind_a,1),'g:^','LineWidth',1.2,'MarkerIndices',38:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,2),va_history_ML_MTS(:,ind_a,2),'r--s','LineWidth',1.2,'MarkerIndices',25:50:200,'MarkerSize',10)
xlabel('Time'); ylabel(strcat('Velocity at node 1'));
ylim([-0.4 0.25]);
    
yyaxis right
% plot(time_UTS,100*abs(v_UTS(:,ind_G)-interp1(time_ref,v_ref(:,ind_G),time_UTS))/den(2),'g-.','LineWidth',1.2); hold on;
plot(time_dta,100*abs(va_history(:,ind_a)-interp1(time_ref,v_ref(:,ind_G),time_dta))/den(2),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10); hold on;
plot(time_dta_ML_MTS(:,:,1),100*abs(va_history_ML_MTS(:,ind_a,1)-interp1(time_ref,v_ref(:,ind_G),time_dta_ML_MTS(:,:,1)))/den(2),'g:^','LineWidth',1.2,'MarkerIndices',38:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,2),100*abs(va_history_ML_MTS(:,ind_a,2)-interp1(time_ref,v_ref(:,ind_G),time_dta_ML_MTS(:,:,2)))/den(2),'r--s','LineWidth',1.2,'MarkerIndices',25:50:200,'MarkerSize',10)
ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
ylim([0 100]);

legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_1_vel.png'));
saveas(gca,strcat('figure/node_1_vel.fig'));

%% Disp 2 in OmegaA
inode = 2; ind_G = 2; ind_a = 1; ind_b = 2;
figure('Position',scrsz,'color','white'); yyaxis left
plot(time_ref,d_ref(:,ind_G),'k-',dr'LineWidth',1.2); hold on;
% plot(time_UTS,d_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
plot(time_dta,da_history(:,ind_a),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,1),da_history_ML_MTS(:,ind_a,1),'g:^','LineWidth',1.2,'MarkerIndices',38:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,2),da_history_ML_MTS(:,ind_a,2),'r--s','LineWidth',1.2,'MarkerIndices',25:50:200,'MarkerSize',10)
xlabel('Time'); ylabel(strcat('Displacement at node 2 in $\Omega^{(1)}$'));
ylim(ylim_d(inode,:));
    
yyaxis right
% plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dta,100*abs(da_history(:,ind_a)-interp1(time_ref,d_ref(:,ind_G),time_dta))/den(1),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50:50:200,'MarkerSize',10); hold on;
plot(time_dta_ML_MTS(:,:,1),100*abs(da_history_ML_MTS(:,ind_a,1)-interp1(time_ref,d_ref(:,ind_G),time_dta_ML_MTS(:,:,1)))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',38:50:200,'MarkerSize',10)
plot(time_dta_ML_MTS(:,:,2),100*abs(da_history_ML_MTS(:,ind_a,2)-interp1(time_ref,d_ref(:,ind_G),time_dta_ML_MTS(:,:,2)))/den(1),'r--s','LineWidth',1.2,'MarkerIndices',25:50:200,'MarkerSize',10)
ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
ylim(ylim_Ed(inode,:));

legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_2a_disp.png'));
saveas(gca,strcat('figure/node_2a_disp.fig'));

%% Disp 2 in OmegaB
inode = 2; ind_G = 2; ind_a = 1; ind_b = 2;
figure('Position',scrsz,'color','white'); yyaxis left
plot(time_ref,d_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
% plot(time_UTS,d_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,db_history(:,ind_b),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50*2:50*2:200*2,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,1),db_history_ML_MTS(:,ind_b,1),'g:^','LineWidth',1.2,'MarkerIndices',38*2:50*2:200*2,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,2),db_history_ML_MTS(:,ind_b,2),'r--s','LineWidth',1.2,'MarkerIndices',25*2:50*2:200*2,'MarkerSize',10)
xlabel('Time'); ylabel(strcat('Displacement at node 2 in $\Omega^{(2)}$'));
ylim(ylim_d(inode,:));
    
yyaxis right
% plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,100*abs(db_history(:,ind_b)-interp1(time_ref,d_ref(:,ind_G),time_dtb))/den(1),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50*2:50*2:200*2,'MarkerSize',10); hold on;
plot(time_dtb_ML_MTS(:,:,1),100*abs(db_history_ML_MTS(:,ind_b,1)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,1)))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',38*2:50*2:200*2,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,2),100*abs(db_history_ML_MTS(:,ind_b,2)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,2)))/den(1),'r--s','LineWidth',1.2,'MarkerIndices',25*2:50*2:200*2,'MarkerSize',10)
ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
ylim(ylim_Ed(inode,:));

legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_2b_disp.png'));
saveas(gca,strcat('figure/node_2b_disp.fig'));

%% Disp 3 in OmegaB
inode = 1; ind_G = 1; ind_b = 1; ind_c = 1;
figure('Position',scrsz,'color','white'); yyaxis left
plot(time_ref,d_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
% plot(time_UTS,d_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,db_history(:,ind_b),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50*2:50*2:200*2,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,1),db_history_ML_MTS(:,ind_b,1),'g:^','LineWidth',1.2,'MarkerIndices',38*2:50*2:200*2,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,2),db_history_ML_MTS(:,ind_b,2),'r--s','LineWidth',1.2,'MarkerIndices',25*2:50*2:200*2,'MarkerSize',10)
xlabel('Time'); ylabel(strcat('Displacement at node 3 in $\Omega^{(2)}$'));
ylim([-0.04 0.025]);
    
yyaxis right
% plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dtb,100*abs(db_history(:,ind_b)-interp1(time_ref,d_ref(:,ind_G),time_dtb))/den(1),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50*2:50*2:200*2,'MarkerSize',10); hold on;
plot(time_dtb_ML_MTS(:,:,1),100*abs(db_history_ML_MTS(:,ind_b,1)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,1)))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',38*2:50*2:200*2,'MarkerSize',10)
plot(time_dtb_ML_MTS(:,:,2),100*abs(db_history_ML_MTS(:,ind_b,2)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,2)))/den(1),'r--s','LineWidth',1.2,'MarkerIndices',25*2:50*2:200*2,'MarkerSize',10)
ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
ylim([0 20]);

legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_3b_disp.png'));
saveas(gca,strcat('figure/node_3b_disp.fig'));

%% Disp 3 in OmegaC
inode = 1; ind_G = 1; ind_b = 1; ind_c = 1;
figure('Position',scrsz,'color','white'); yyaxis left
plot(time_ref,d_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
% plot(time_UTS,d_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
plot(time_dtc,dc_history(:,ind_c),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50*5:50*5:200*5,'MarkerSize',10)
plot(time_dtc_ML_MTS(:,:,1),dc_history_ML_MTS(:,ind_c,1),'g:^','LineWidth',1.2,'MarkerIndices',38*5:50*5:200*5,'MarkerSize',10)
plot(time_dtc_ML_MTS(:,:,2),dc_history_ML_MTS(:,ind_c,2),'r--s','LineWidth',1.2,'MarkerIndices',25*5:50*5:200*5,'MarkerSize',10)
xlabel('Time'); ylabel(strcat('Displacement at node 3 in $\Omega^{(3)}$'));
ylim([-0.04 0.025]);
    
yyaxis right
% plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
plot(time_dtc,100*abs(dc_history(:,ind_c)-interp1(time_ref,d_ref(:,ind_G),time_dtc))/den(1),'-.o','LineWidth',1.2,'Color','#FFCC66','MarkerIndices',50*5:50*5:200*5,'MarkerSize',10); hold on;
plot(time_dtc_ML_MTS(:,:,1),100*abs(dc_history_ML_MTS(:,ind_c,1)-interp1(time_ref,d_ref(:,ind_G),time_dtc_ML_MTS(:,:,1)))/den(1),'g:^','LineWidth',1.2,'MarkerIndices',38*5:50*5:200*5,'MarkerSize',10)
plot(time_dtc_ML_MTS(:,:,2),100*abs(dc_history_ML_MTS(:,ind_c,2)-interp1(time_ref,d_ref(:,ind_G),time_dtc_ML_MTS(:,:,2)))/den(1),'r--s','LineWidth',1.2,'MarkerIndices',25*5:50*5:200*5,'MarkerSize',10)
ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
ylim([0 20]);

legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
set(gcf,'color','white');
set(gca,'fontsize',14)

ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
saveas(gca,strcat('figure/node_3c_disp.png'));
saveas(gca,strcat('figure/node_3c_disp.fig'));
