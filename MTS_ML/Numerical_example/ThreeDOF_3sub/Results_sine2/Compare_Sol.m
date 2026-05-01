% error for 9-story building
clc; clear all; close all;

UTS_ref_file = 'Sol_TR_ref.mat';
MTS_ref_file = 'Sol_VC-TR_ref.mat';
UTS_file = 'Sol_TR.mat';
MTS_file = 'Sol_VC-TR.mat';
ML_MTS_file = {'Sol_ML_MTS_L_order_3sub_Network_LSTM.mat','Sol_ML_MTS_L_3sub_Network_LSTM.mat'};
legendcell_ML_MTS = {'ML-MTS-L','ML-MTS-L-2'};
% ML_MTS_file = {'Sol_ML_MTS_L_order_3sub_Network_LSTM.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_Dense.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_Dense_2.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_Dense_3.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_Dense_4.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_Dense_5.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_Dense_6.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_w_attention.mat', ...
%                'Sol_ML_MTS_L_order_3sub_Network_LSTM_simple.mat', ...
%                'Sol_ML_MTS_d_3sub_Network_LSTM'};
% legendcell_ML_MTS = {'ML-MTS-L-0', ...
%                      'ML-MTS-L-1', ...
%                      'ML-MTS-L-2', ...
%                      'ML-MTS-L-3', ...
%                      'ML-MTS-L-4', ...
%                      'ML-MTS-L-5', ...
%                      'ML-MTS-L-6', ...
%                      'ML-MTS-L-a', ...
%                      'ML-MTS-L-s', ...
%                      'ML-MTS-d'};
ML_file = {};
legendcell_ML = {};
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
Diff_dc = abs(dc_history - (interp1(time_ref,d_ref_c,time_dtc)));
Diff_vc = abs(vc_history - (interp1(time_ref,v_ref_c,time_dtc)));
Diff_ac = abs(ac_history - (interp1(time_ref,a_ref_c,time_dtc)));
MaxErr = [max(Diff_da,[],'all'), max(Diff_va,[],'all'), max(Diff_aa,[],'all');
          max(Diff_db,[],'all'), max(Diff_vb,[],'all'), max(Diff_ab,[],'all');
          max(Diff_dc,[],'all'), max(Diff_vc,[],'all'), max(Diff_ac,[],'all')];
AvgErr = [sum(Diff_da,'all'), sum(Diff_va,'all'), sum(Diff_aa,'all');
          sum(Diff_db,'all'), sum(Diff_vb,'all'), sum(Diff_ab,'all');
          sum(Diff_dc,'all'), sum(Diff_vc,'all'), sum(Diff_ac,'all')];
MaxErr_G = max(MaxErr);
AvgErr_G = sum(AvgErr)/(numel(da_history)+numel(db_history)+numel(dc_history));
RelErr_MTS = MaxErr_G./den*100;
AvgErr_MTS = AvgErr_G./den*100;
mAB = round((size(db_history,1)-1)/(size(da_history,1)-1));
mAC = round((size(dc_history,1)-1)/(size(da_history,1)-1));
Driftdisp_MTS=max(max(abs(ca(Idoffree,doffreeA)*da_history'+cb(Idoffree,doffreeB)*db_history(1:mAB:end,:)'+cc(Idoffree,doffreeC)*dc_history(1:mAC:end,:)')))*100;
Driftvel_MTS=max(max(abs(ca(Idoffree,doffreeA)*va_history'+cb(Idoffree,doffreeB)*vb_history(1:mAB:end,:)'+cc(Idoffree,doffreeC)*vc_history(1:mAC:end,:)')))*100;
Driftacc_MTS=max(max(abs(ca(Idoffree,doffreeA)*aa_history'+cb(Idoffree,doffreeB)*ab_history(1:mAB:end,:)'+cc(Idoffree,doffreeC)*ac_history(1:mAC:end,:)')))*100;

% ML-MTS
if ~isempty(ML_MTS_file)
    clear RelErr_ML_MTS AvgErr_ML_MTS Driftdisp_ML_MTS
    for indMLMTS = 1:length(ML_MTS_file)
        Diff_da = abs(da_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_a,time_dta_ML_MTS(:,:,indMLMTS))));
        Diff_va = abs(va_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_a,time_dta_ML_MTS(:,:,indMLMTS))));
        Diff_aa = abs(aa_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_a,time_dta_ML_MTS(:,:,indMLMTS))));
        Diff_db = abs(db_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_b,time_dtb_ML_MTS(:,:,indMLMTS))));
        Diff_vb = abs(vb_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_b,time_dtb_ML_MTS(:,:,indMLMTS))));
        Diff_ab = abs(ab_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_b,time_dtb_ML_MTS(:,:,indMLMTS))));
        Diff_dc = abs(dc_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,d_ref_c,time_dtc_ML_MTS(:,:,indMLMTS))));
        Diff_vc = abs(vc_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,v_ref_c,time_dtc_ML_MTS(:,:,indMLMTS))));
        Diff_ac = abs(ac_history_ML_MTS(:,:,indMLMTS) - (interp1(time_ref,a_ref_c,time_dtc_ML_MTS(:,:,indMLMTS))));
        MaxErr = [max(Diff_da,[],'all'), max(Diff_va,[],'all'), max(Diff_aa,[],'all');
                  max(Diff_db,[],'all'), max(Diff_vb,[],'all'), max(Diff_ab,[],'all');
                  max(Diff_dc,[],'all'), max(Diff_vc,[],'all'), max(Diff_ac,[],'all')];
        AvgErr = [sum(Diff_da,'all'), sum(Diff_va,'all'), sum(Diff_aa,'all');
                  sum(Diff_db,'all'), sum(Diff_vb,'all'), sum(Diff_ab,'all');
                  sum(Diff_dc,'all'), sum(Diff_vc,'all'), sum(Diff_ac,'all')];
        MaxErr_G = max(MaxErr);
        AvgErr_G = sum(AvgErr)/(numel(da_history_ML_MTS(:,:,indMLMTS))+numel(db_history_ML_MTS(:,:,indMLMTS))+numel(dc_history_ML_MTS(:,:,indMLMTS)));
        RelErr_ML_MTS(indMLMTS,:) = MaxErr_G./den*100;
        AvgErr_ML_MTS(indMLMTS,:) = AvgErr_G./den*100;
        mAB = round((size(db_history_ML_MTS(:,:,indMLMTS),1)-1)/(size(da_history_ML_MTS(:,:,indMLMTS),1)-1));
        mAC = round((size(dc_history_ML_MTS(:,:,indMLMTS),1)-1)/(size(da_history_ML_MTS(:,:,indMLMTS),1)-1));
        Driftdisp_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*da_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*db_history_ML_MTS(1:mAB:end,:,indMLMTS)'+cc(Idoffree,doffreeC)*dc_history_ML_MTS(1:mAC:end,:,indMLMTS)')))*100;
        Driftvel_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*va_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*vb_history_ML_MTS(1:mAB:end,:,indMLMTS)'+cc(Idoffree,doffreeC)*vc_history_ML_MTS(1:mAC:end,:,indMLMTS)')))*100;
        Driftacc_ML_MTS(indMLMTS,:)=max(max(abs(ca(Idoffree,doffreeA)*aa_history_ML_MTS(:,:,indMLMTS)'+cb(Idoffree,doffreeB)*ab_history_ML_MTS(1:mAB:end,:,indMLMTS)'+cc(Idoffree,doffreeC)*ac_history_ML_MTS(1:mAC:end,:,indMLMTS)')))*100;
    end
else
    RelErr_ML_MTS = [];
    AvgErr_ML_MTS = [];
    Driftdisp_ML_MTS = [];
    Driftvel_ML_MTS = [];
    Driftacc_ML_MTS = [];
end

% ML
if ~isempty(ML_file)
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
else
    RelErr_ML = [];
    AvgErr_ML = [];
    Driftdisp_ML = [];
    Driftvel_ML = [];
    Driftacc_ML = [];
end

% Print
diary RelativeError.txt
Method = [{'UTS','MTS'}, legendcell_ML_MTS, legendcell_ML]';
RelErr = [RelErr_UTS; RelErr_MTS; RelErr_ML_MTS; RelErr_ML];
AvgErr = [AvgErr_UTS; AvgErr_MTS; AvgErr_ML_MTS; AvgErr_ML];
MaxDrift = [[Driftdisp_UTS; Driftdisp_MTS; Driftdisp_ML_MTS; Driftdisp_ML], ...
            [Driftvel_UTS; Driftvel_MTS; Driftvel_ML_MTS; Driftvel_ML], ...
            [Driftacc_UTS; Driftacc_MTS; Driftacc_ML_MTS; Driftacc_ML]];
T = table(Method,RelErr,AvgErr,MaxDrift);
T.Properties.VariableNames = {'Method','Rel. Max. Err. - d,v,a (\%)', 'Rel. Avg. Err. - d,v,a (\%)', 'Max. Drift - d,v,a'}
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
if ~isempty(ML_MTS_file)
    clear RelErr_L_ML_MTS AvgErr_L_ML_MTS
    for indMLMTS = 1:length(ML_MTS_file)
        if ~contains(ML_MTS_file{indMLMTS},'_L_'); indMLMTS = indMLMTS - 1; break; end
        Diff_L = abs(lambda_history_ML_MTS(:,:,indMLMTS) - (interp1(time_lambda_ref,lambda_history_ref,time_lambda_ML_MTS(:,:,indMLMTS))));
        MaxErr_L = max(Diff_L,[],'all');
        AvgErr_L = sum(Diff_L,'all')/numel(lambda_history_ML_MTS(:,:,indMLMTS));
        RelErr_L_ML_MTS(indMLMTS,:) = MaxErr_L./den_L*100;
        AvgErr_L_ML_MTS(indMLMTS,:) = AvgErr_L./den_L*100;    
    end
else
    RelErr_L_ML_MTS = [];
    AvgErr_L_ML_MTS = [];
end

% Print
diary RelativeError.txt
Method = [{'MTS'}, legendcell_ML_MTS{1:indMLMTS}]';
RelErr_L = [RelErr_L_MTS; RelErr_L_ML_MTS];
AvgErr_L = [AvgErr_L_MTS; AvgErr_L_ML_MTS];
T = table(Method,RelErr_L,AvgErr_L);
T.Properties.VariableNames = {'Method','Rel. Max. Err. - L (\%)', 'Rel. Avg. Err. - L (\%)'}
diary off
%% Plot (node 1:3) - Disp
for inode = 1:3
    ind_I = [];

    ind = find(abs(nodesA(:,1)-0)<1e-4 & abs(nodesA(:,2)-inode)<1e-4);
    tempp = zeros(size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecA) = []; ind_a = find(tempp==1);
    ind_I = [ind_I; find(ca(Idoffree,ind)==1)];
    
    ind = find(abs(nodesB(:,1)-0)<1e-4 & abs(nodesB(:,2)-inode)<1e-4);
    tempp = zeros(size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind_b = find(tempp==1);
    ind_I = [ind_I; find(cb(Idoffree,ind)==-1)];

    ind = find(abs(nodesC(:,1)-0)<1e-4 & abs(nodesC(:,2)-inode)<1e-4);
    tempp = zeros(size(nodesC,1),1); tempp(ind) = 1; tempp(dofspecC) = []; ind_c = find(tempp==1);
    ind_I = [ind_I; find(cc(Idoffree,ind)==1)];

    ind_I = unique(ind_I);

    ind = find(abs(nodes(:,1)-0)<1e-4 & abs(nodes(:,2)-inode)<1e-4);
    tempp = zeros(size(nodes,1),1);  tempp(ind) = 1; tempp(dofspec) = []; ind_G = find(tempp==1);

    % Plot
    scrsz = [80 80 1050 450];
    legendcell = {'Reference','UTS'};
    % Disp
    figure('Position',scrsz,'color','white'); yyaxis left
    plot(time_ref,d_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
    plot(time_UTS,d_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
    if ~isempty(ind_a)
        plot(time_dta,da_history(:,ind_a),'bo','LineWidth',1.2)
        legendcell = [legendcell, {'MTS (1)'}];
    end
    if ~isempty(ind_b)
        plot(time_dtb,db_history(:,ind_b),'bs','LineWidth',1.2)
        legendcell = [legendcell, {'MTS (2)'}];
    end
    if ~isempty(ind_c)
        plot(time_dtc,dc_history(:,ind_c),'b^-','LineWidth',1.2)
        legendcell = [legendcell, {'MTS (3)'}];
    end
    color_order = lines(length(ML_MTS_file)+length(ML_file));
    if ~isempty(ML_MTS_file)
        for indMLMTS = 1:length(ML_MTS_file)
            if ~isempty(ind_a)
                plot(time_dta_ML_MTS(:,:,indMLMTS),da_history_ML_MTS(:,ind_a,indMLMTS),'o','LineWidth',1.2,'Color',color_order(indMLMTS,:))
                legendcell = [legendcell, {strcat(legendcell_ML_MTS{indMLMTS},' (1)')}];
            end
            if ~isempty(ind_b)
                plot(time_dtb_ML_MTS(:,:,indMLMTS),db_history_ML_MTS(:,ind_b,indMLMTS),'s','LineWidth',1.2,'Color',color_order(indMLMTS,:))
                legendcell = [legendcell, {strcat(legendcell_ML_MTS{indMLMTS},' (2)')}];
            end
            if ~isempty(ind_c)
                plot(time_dtc_ML_MTS(:,:,indMLMTS),dc_history_ML_MTS(:,ind_c,indMLMTS),'^-','LineWidth',1.2,'Color',color_order(indMLMTS,:))
                legendcell = [legendcell, {strcat(legendcell_ML_MTS{indMLMTS},' (3)')}];
            end
        end
    end
    if ~isempty(ML_file)
        for indML = 1:length(ML_file)
            plot(time_dt_ML(:,:,indML),d_history_ML(:,ind_G,indML),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
        end
    end
    xlabel('Time'); ylabel(strcat('Displacement at node ',num2str(inode)));
    switch inode
        case 1
            ylim([-0.8 0.4]);
        case 2
            ylim([-1.6 0.8]);
        case 3
            ylim([-5 2.2]);
    end
    
    yyaxis right
    plot(time_UTS,100*abs(d_UTS(:,ind_G)-interp1(time_ref,d_ref(:,ind_G),time_UTS))/den(1),'g-.','LineWidth',1.2); hold on;
    if ~isempty(ind_a)
        plot(time_dta,100*abs(da_history(:,ind_a)-interp1(time_ref,d_ref(:,ind_G),time_dta))/den(1),'bo','LineWidth',1.2)
    end
    if ~isempty(ind_b)
        plot(time_dtb,100*abs(db_history(:,ind_b)-interp1(time_ref,d_ref(:,ind_G),time_dtb))/den(1),'bs','LineWidth',1.2)
    end
    if ~isempty(ind_c)
        plot(time_dtc,100*abs(dc_history(:,ind_c)-interp1(time_ref,d_ref(:,ind_G),time_dtc))/den(1),'b^','LineWidth',1.2)
    end
    if ~isempty(ML_MTS_file)
        for indMLMTS = 1:length(ML_MTS_file)
            if ~isempty(ind_a)
                plot(time_dta_ML_MTS(:,:,indMLMTS),100*abs(da_history_ML_MTS(:,ind_a,indMLMTS)-interp1(time_ref,d_ref(:,ind_G),time_dta_ML_MTS(:,:,indMLMTS)))/den(1),'o','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_b)
                plot(time_dtb_ML_MTS(:,:,indMLMTS),100*abs(db_history_ML_MTS(:,ind_b,indMLMTS)-interp1(time_ref,d_ref(:,ind_G),time_dtb_ML_MTS(:,:,indMLMTS)))/den(1),'s','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_c)
                plot(time_dtc_ML_MTS(:,:,indMLMTS),100*abs(dc_history_ML_MTS(:,ind_c,indMLMTS)-interp1(time_ref,d_ref(:,ind_G),time_dtc_ML_MTS(:,:,indMLMTS)))/den(1),'^','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
    end
    if ~isempty(ML_file)
        for indML = 1:length(ML_file)
            plot(time_dt_ML(:,:,indML),100*abs(d_history_ML(:,ind_G,indML)-interp1(time_ref,d_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(1),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
        end
    end
    ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
    switch inode
        case 1
            ylim([0 1]*100);
        case 2
            ylim([0 1]*100);
        case 3
            ylim([0 1]*100);
    end
    
    legendcell = [legendcell, legendcell_ML];
    legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
    set(gcf,'color','white');
    set(gca,'fontsize',14)
    
    ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
    saveas(gca,strcat('figure/node_',num2str(inode),'_disp.png'));
    saveas(gca,strcat('figure/node_',num2str(inode),'_disp.fig'));

    % Vel
    figure('Position',scrsz,'color','white'); yyaxis left
    plot(time_ref,v_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
    plot(time_UTS,v_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
    if ~isempty(ind_a)
        plot(time_dta,va_history(:,ind_a),'bo','LineWidth',1.2)
    end
    if ~isempty(ind_b)
        plot(time_dtb,vb_history(:,ind_b),'bs','LineWidth',1.2)
    end
    if ~isempty(ind_c)
        plot(time_dtc,vc_history(:,ind_c),'b^-','LineWidth',1.2)
    end
    color_order = lines(length(ML_MTS_file)+length(ML_file));
    if ~isempty(ML_MTS_file)
        for indMLMTS = 1:length(ML_MTS_file)
            if ~isempty(ind_a)
                plot(time_dta_ML_MTS(:,:,indMLMTS),va_history_ML_MTS(:,ind_a,indMLMTS),'o','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_b)
                plot(time_dtb_ML_MTS(:,:,indMLMTS),vb_history_ML_MTS(:,ind_b,indMLMTS),'s','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_c)
                plot(time_dtc_ML_MTS(:,:,indMLMTS),vc_history_ML_MTS(:,ind_c,indMLMTS),'^-','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
    end
    if ~isempty(ML_file)
        for indML = 1:length(ML_file)
            plot(time_dt_ML(:,:,indML),v_history_ML(:,ind_G,indML),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
        end
    end
    xlabel('Time'); ylabel(strcat('Velocity at node ',num2str(inode)));
    switch inode
        case 1
            ylim([-0.08 0.04]*10);
        case 2
            ylim([-0.16 0.08]*10);
        case 3
            ylim([-0.5 0.22]*10);
    end
    
    yyaxis right
    plot(time_UTS,100*abs(v_UTS(:,ind_G)-interp1(time_ref,v_ref(:,ind_G),time_UTS))/den(2),'g-.','LineWidth',1.2); hold on;
    if ~isempty(ind_a)
        plot(time_dta,100*abs(va_history(:,ind_a)-interp1(time_ref,v_ref(:,ind_G),time_dta))/den(2),'bo','LineWidth',1.2)
    end
    if ~isempty(ind_b)
        plot(time_dtb,100*abs(vb_history(:,ind_b)-interp1(time_ref,v_ref(:,ind_G),time_dtb))/den(2),'bs','LineWidth',1.2)
    end
    if ~isempty(ind_c)
        plot(time_dtc,100*abs(vc_history(:,ind_c)-interp1(time_ref,v_ref(:,ind_G),time_dtc))/den(2),'b^','LineWidth',1.2)
    end
    if ~isempty(ML_MTS_file)
        for indMLMTS = 1:length(ML_MTS_file)
            if ~isempty(ind_a)
                plot(time_dta_ML_MTS(:,:,indMLMTS),100*abs(va_history_ML_MTS(:,ind_a,indMLMTS)-interp1(time_ref,v_ref(:,ind_G),time_dta_ML_MTS(:,:,indMLMTS)))/den(2),'o','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_b)
                plot(time_dtb_ML_MTS(:,:,indMLMTS),100*abs(vb_history_ML_MTS(:,ind_b,indMLMTS)-interp1(time_ref,v_ref(:,ind_G),time_dtb_ML_MTS(:,:,indMLMTS)))/den(2),'s','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_c)
                plot(time_dtc_ML_MTS(:,:,indMLMTS),100*abs(vc_history_ML_MTS(:,ind_c,indMLMTS)-interp1(time_ref,v_ref(:,ind_G),time_dtc_ML_MTS(:,:,indMLMTS)))/den(2),'^','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
    end
    if ~isempty(ML_file)
        for indML = 1:length(ML_file)
            plot(time_dt_ML(:,:,indML),100*abs(d_history_ML(:,ind_G,indML)-interp1(time_ref,v_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(2),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
        end
    end
    ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
    switch inode
        case 1
            ylim([0 1]*100);
        case 2
            ylim([0 1]*100);
        case 3
            ylim([0 1]*100);
    end
    
    legendcell = [legendcell, legendcell_ML];
    legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
    set(gcf,'color','white');
    set(gca,'fontsize',14)
    
    ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
    saveas(gca,strcat('figure/node_',num2str(inode),'_vel.png'));
    saveas(gca,strcat('figure/node_',num2str(inode),'_vel.fig'));

    % Acc
    figure('Position',scrsz,'color','white'); yyaxis left
    plot(time_ref,a_ref(:,ind_G),'k-','LineWidth',1.2); hold on;
    plot(time_UTS,a_UTS(:,ind_G),'g-.','LineWidth',1.2); hold on;
    if ~isempty(ind_a)
        plot(time_dta,aa_history(:,ind_a),'bo','LineWidth',1.2)
    end
    if ~isempty(ind_b)
        plot(time_dtb,ab_history(:,ind_b),'bs','LineWidth',1.2)
    end
    if ~isempty(ind_c)
        plot(time_dtc,ac_history(:,ind_c),'b^-','LineWidth',1.2)
    end
    color_order = lines(length(ML_MTS_file)+length(ML_file));
    if ~isempty(ML_MTS_file)
        for indMLMTS = 1:length(ML_MTS_file)
            if ~isempty(ind_a)
                plot(time_dta_ML_MTS(:,:,indMLMTS),aa_history_ML_MTS(:,ind_a,indMLMTS),'o','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_b)
                plot(time_dtb_ML_MTS(:,:,indMLMTS),ab_history_ML_MTS(:,ind_b,indMLMTS),'s','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_c)
                plot(time_dtc_ML_MTS(:,:,indMLMTS),ac_history_ML_MTS(:,ind_c,indMLMTS),'^-','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
    end
    if ~isempty(ML_file)
        for indML = 1:length(ML_file)
            plot(time_dt_ML(:,:,indML),a_history_ML(:,ind_G,indML),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
        end
    end
    xlabel('Time'); ylabel(strcat('Acceleration at node ',num2str(inode)));
    switch inode
        case 1
            ylim([-0.08 0.04]*10);
        case 2
            ylim([-0.16 0.08]*10);
        case 3
            ylim([-0.5 0.22]*10);
    end
    
    yyaxis right
    plot(time_UTS,100*abs(a_UTS(:,ind_G)-interp1(time_ref,a_ref(:,ind_G),time_UTS))/den(3),'g-.','LineWidth',1.2); hold on;
    if ~isempty(ind_a)
        plot(time_dta,100*abs(aa_history(:,ind_a)-interp1(time_ref,a_ref(:,ind_G),time_dta))/den(3),'bo','LineWidth',1.2)
    end
    if ~isempty(ind_b)
        plot(time_dtb,100*abs(ab_history(:,ind_b)-interp1(time_ref,a_ref(:,ind_G),time_dtb))/den(3),'bs','LineWidth',1.2)
    end
    if ~isempty(ind_c)
        plot(time_dtc,100*abs(ac_history(:,ind_c)-interp1(time_ref,a_ref(:,ind_G),time_dtc))/den(3),'b^','LineWidth',1.2)
    end
    if ~isempty(ML_MTS_file)
        for indMLMTS = 1:length(ML_MTS_file)
            if ~isempty(ind_a)
                plot(time_dta_ML_MTS(:,:,indMLMTS),100*abs(aa_history_ML_MTS(:,ind_a,indMLMTS)-interp1(time_ref,a_ref(:,ind_G),time_dta_ML_MTS(:,:,indMLMTS)))/den(3),'o','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_b)
                plot(time_dtb_ML_MTS(:,:,indMLMTS),100*abs(ab_history_ML_MTS(:,ind_b,indMLMTS)-interp1(time_ref,a_ref(:,ind_G),time_dtb_ML_MTS(:,:,indMLMTS)))/den(3),'s','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
            if ~isempty(ind_c)
                plot(time_dtc_ML_MTS(:,:,indMLMTS),100*abs(ac_history_ML_MTS(:,ind_c,indMLMTS)-interp1(time_ref,a_ref(:,ind_G),time_dtc_ML_MTS(:,:,indMLMTS)))/den(3),'^','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
    end
    if ~isempty(ML_file)
        for indML = 1:length(ML_file)
            plot(time_dt_ML(:,:,indML),100*abs(a_history_ML(:,ind_G,indML)-interp1(time_ref,a_ref(:,ind_G),time_dt_ML(:,:,indML)))/den(3),'--','LineWidth',1.2,'Color',color_order(length(ML_MTS_file)+indML,:))
        end
    end
    ylabel('Relative error (\%)'); set(gcf,'color','white'); set(gca,'fontsize',14)
    switch inode
        case 1
            ylim([0 1]*3*100);
        case 2
            ylim([0 1]*5*100);
        case 3
            ylim([0 1]*15*100);
    end
    
    legendcell = [legendcell, legendcell_ML];
    legend(legendcell,'color','none','NumColumns',3); legend('boxoff')
    set(gcf,'color','white');
    set(gca,'fontsize',14)
    
    ax = gca; ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
    saveas(gca,strcat('figure/node_',num2str(inode),'_acc.png'));
    saveas(gca,strcat('figure/node_',num2str(inode),'_acc.fig'));
    
    % Lagrane multipliers
    if ~isempty(ind_I)
        figure('Position',scrsz,'color','white');
        yyaxis left
        plot(time_lambda_ref,lambda_history_ref(:,ind_I),'k-','LineWidth',1.2); hold on;
        plot(time_lambda,lambda_history(:,ind_I),'b-.','LineWidth',1.2)
        color_order = lines(length(ML_MTS_file)+length(ML_file));
        if ~isempty(ML_MTS_file)
            for indMLMTS = 1:length(ML_MTS_file)
                if ~contains(ML_MTS_file{indMLMTS},'_L_'); indMLMTS = indMLMTS - 1; break; end
                plot(time_lambda_ML_MTS(:,:,indMLMTS),lambda_history_ML_MTS(:,ind_I,indMLMTS),'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
        xlabel('Time'); ylabel(strcat('Lagrange multipliers at node ',num2str(inode)));
        switch inode
            case 1
                ylim([-1 1]);
            case 2
                ylim([-1 1]);
        end
        
        yyaxis right
        plot(time_lambda,100*abs(lambda_history(:,ind_I)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda))/den_L,'b-.','LineWidth',1.2)
        if ~isempty(ML_MTS_file)
            for indMLMTS = 1:length(ML_MTS_file)
                if ~contains(ML_MTS_file{indMLMTS},'_L_'); indMLMTS = indMLMTS - 1; break; end
                plot(time_lambda_ML_MTS(:,:,indMLMTS),100*abs(lambda_history_ML_MTS(:,ind_I,indMLMTS)-interp1(time_lambda_ref,lambda_history_ref(:,ind_I),time_lambda_ML_MTS(:,:,indMLMTS)))/den_L,'--','LineWidth',1.2,'Color',color_order(indMLMTS,:))
            end
        end
        ylabel('Relative error (\%)')
        set(gcf,'color','white');
        set(gca,'fontsize',14)
        switch inode
            case 1
                ylim([0 100]);
            case 2
                ylim([0 100]);
        end        
        xlim([0 time_lambda(end)])
        
        legendcell_L = [{'Reference','MTS'}, legendcell_ML_MTS(1:indMLMTS)];
        legend(legendcell_L,'color','none','NumColumns',3); legend('boxoff')
        set(gcf,'color','white');
        set(gca,'fontsize',14)
        
        ax = gca;        ax.YAxis(1).Color = 'k';        ax.YAxis(2).Color = 'k';
        saveas(gca,strcat('figure/node_',num2str(inode),'_L.png'));
        saveas(gca,strcat('figure/node_',num2str(inode),'_L.fig'));
    end
end