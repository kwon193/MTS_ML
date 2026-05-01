% error for metamaterial
clc; clear all; close all;
addpath('../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

ref1file = 'reference_sol_Elcentro_TI_GS4_scheme.mat';
% ref2file = 'reference_sol_Kobe_TI_U0V0(0,1,0).mat';

folername = 'Results_DataSet8_Network-1_SAV0_ForceMultiple_Noise0_AlgML';
%%
load(ref1file);
den_d = (max(max(abs(d_ref)))-min(min(abs(d_ref))));
den_v = (max(max(abs(v_ref)))-min(min(abs(v_ref))));
den_a = (max(max(abs(a_ref)))-min(min(abs(a_ref))));
% load(ref2file);
% Diff_ref = [max(max(abs((d_ref_1-d_ref))))/den_d, ...
%     max(max(abs((v_ref_1-v_ref))))/den_v, ...
%     max(max(abs((a_ref_1-a_ref))))/den_a]*100;
% rel difference (d,v,a): 1.5545e-8 %, 3.3919e-8 %, 5.1063e-4 %

load("Make_MK/FE2dB3-Dynamic_RE_Structure1-remove-INP.mat");

S2WAdof = unique([3*S2WA-2 3*S2WA-1 3*S2WA]); S2WBdof = unique([3*S2WB-2 3*S2WB-1 3*S2WB]);
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));

d_ref_a = d_ref(:,S2WAdof); d_ref_b = d_ref(:,S2WBdof); 
v_ref_a = v_ref(:,S2WAdof); v_ref_b = v_ref(:,S2WBdof); 
a_ref_a = a_ref(:,S2WAdof); a_ref_b = a_ref(:,S2WBdof); 

%%
load(strcat('UTS_sol_Elcentro_TI_GS4_scheme.mat'));
MaxErr = [max(max(abs(d_UTS - (interp1(time_ref,d_ref,time_UTS))))), ...
    max(max(abs(v_UTS - (interp1(time_ref,v_ref,time_UTS))))), ...
    max(max(abs(a_UTS - (interp1(time_ref,a_ref,time_UTS)))))];
AvgErr = [sum(sum(abs(d_UTS - (interp1(time_ref,d_ref,time_UTS))))), ...
    sum(sum(abs(v_UTS - (interp1(time_ref,v_ref,time_UTS))))), ...
    sum(sum(abs(a_UTS - (interp1(time_ref,a_ref,time_UTS)))))];
MaxErr_A = [max(MaxErr(1)), max(MaxErr(2)), max(MaxErr(3))];
AvgErr_A = AvgErr/(numel(d_UTS));
RelErr_UTS = MaxErr_A./[den_d, den_v, den_a]*100;
AvgErr_UTS = AvgErr_A./[den_d, den_v, den_a]*100;
Driftdisp_UTS = 0;

load(strcat(folername,'/Data_MTS_VC'));
da_history_VC = da_history; db_history_VC = db_history;
va_history_VC = va_history; vb_history_VC = vb_history;
aa_history_VC = aa_history; ab_history_VC = ab_history;
MaxErr = [max(max(abs(da_history_VC - (interp1(time_ref,d_ref_a,time_dta))))), ...
    max(max(abs(db_history_VC - (interp1(time_ref,d_ref_b,time_dtb))))), ...
    max(max(abs(va_history_VC - (interp1(time_ref,v_ref_a,time_dta))))), ...
    max(max(abs(vb_history_VC - (interp1(time_ref,v_ref_b,time_dtb))))), ...
    max(max(abs(aa_history_VC - (interp1(time_ref,a_ref_a,time_dta))))), ...
    max(max(abs(ab_history_VC - (interp1(time_ref,a_ref_b,time_dtb)))))];
AvgErr = [sum(sum(abs(da_history_VC - (interp1(time_ref,d_ref_a,time_dta)))))+ ...
    sum(sum(abs(db_history_VC - (interp1(time_ref,d_ref_b,time_dtb))))), ...
    sum(sum(abs(va_history_VC - (interp1(time_ref,v_ref_a,time_dta)))))+ ...
    sum(sum(abs(vb_history_VC - (interp1(time_ref,v_ref_b,time_dtb))))), ...
    sum(sum(abs(aa_history_VC - (interp1(time_ref,a_ref_a,time_dta)))))+ ...
    sum(sum(abs(ab_history_VC - (interp1(time_ref,a_ref_b,time_dtb)))))];
MaxErr_A = [max(MaxErr(1:2)), max(MaxErr(3:4)), max(MaxErr(5:6))];
AvgErr_A = AvgErr/(numel(da_history_VC)+numel(db_history_VC));
RelErr_VC = MaxErr_A./[den_d, den_v, den_a]*100;
AvgErr_VC = AvgErr_A./[den_d, den_v, den_a]*100;
mAB = round((size(db_history_VC,1)-1)/(size(da_history_VC,1)-1));
Driftdisp_VC=max(max(abs(ca(Idoffree,doffreeA)*da_history_VC'+cb(Idoffree,doffreeB)*db_history_VC(1:mAB:end,:)')))*100;



load(strcat(folername,'/Data_MLMTS'));
MaxErr = [max(max(abs(da_history_NN - (interp1(time_ref,d_ref_a,time_dta_NN))))), ...
    max(max(abs(db_history_NN - (interp1(time_ref,d_ref_b,time_dtb_NN))))), ...
    max(max(abs(va_history_NN - (interp1(time_ref,v_ref_a,time_dta_NN))))), ...
    max(max(abs(vb_history_NN - (interp1(time_ref,v_ref_b,time_dtb_NN))))), ...
    max(max(abs(aa_history_NN - (interp1(time_ref,a_ref_a,time_dta_NN))))), ...
    max(max(abs(ab_history_NN - (interp1(time_ref,a_ref_b,time_dtb_NN)))))];
AvgErr = [sum(sum(abs(da_history_NN - (interp1(time_ref,d_ref_a,time_dta_NN)))))+ ...
    sum(sum(abs(db_history_NN - (interp1(time_ref,d_ref_b,time_dtb_NN))))), ...
    sum(sum(abs(va_history_NN - (interp1(time_ref,v_ref_a,time_dta_NN)))))+ ...
    sum(sum(abs(vb_history_NN - (interp1(time_ref,v_ref_b,time_dtb_NN))))), ...
    sum(sum(abs(aa_history_NN - (interp1(time_ref,a_ref_a,time_dta_NN)))))+ ...
    sum(sum(abs(ab_history_NN - (interp1(time_ref,a_ref_b,time_dtb_NN)))))];
MaxErr_A = [max(MaxErr(1:2)), max(MaxErr(3:4)), max(MaxErr(5:6))];
AvgErr_A = AvgErr/(numel(da_history)+numel(db_history));
RelErr_NN = MaxErr_A./[den_d, den_v, den_a]*100;
AvgErr_NN = AvgErr_A./[den_d, den_v, den_a]*100;
mAB = round((size(db_history_NN,1)-1)/(size(da_history_NN,1)-1));
Driftdisp_NN=max(max(abs(ca(Idoffree,doffreeA)*da_history_NN'+cb(Idoffree,doffreeB)*db_history_NN(1:mAB:end,:)')))*100;



[RelErr_UTS; RelErr_VC; RelErr_NN]
[AvgErr_UTS; AvgErr_VC; AvgErr_NN]
[Driftdisp_UTS; Driftdisp_VC; Driftdisp_NN]


d_UTS_b = d_UTS(:,S2WBdof); 
d_UTS_a = d_UTS(:,S2WAdof); 
%%
node_re = find(abs(nodesB(:,1)-175)<1e-7 & abs(nodesB(:,2)-130)<1e-7);
ind = 3*node_re-2;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind = find(tempp==1);

scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');

plot(time_ref,d_ref_b(:,ind),'k-','LineWidth',1.5); hold on
plot(time_UTS,d_UTS_b(:,ind),'g-','LineWidth',1.5)
plot(time_dtb,db_history_VC(:,ind),'b--','LineWidth',1.5)
plot(time_dtb_NN,db_history_NN(:,ind),'r--','LineWidth',1.5)
legend('Reference','UTS','MTS','ML-assisted MTS','color','none','NumColumns',2)
legend('boxoff')
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
set(gcf,'color','white');
set(gca,'fontsize',14)


%%
ind = 1;
figure;
plot(time_ref,d_ref_a(:,ind),'k-','LineWidth',1.2); hold on
plot(time_UTS,d_UTS_a(:,ind),'b--','LineWidth',1.2)
plot(time_dta,da_history_VC(:,ind),'g-','LineWidth',1.2)
plot(time_dta_NN,da_history_NN(:,ind),'r--','LineWidth',1.2)
legend('Reference','UTS','MTS','ML-assisted MTS')
xlabel('Time (sec)'); ylabel('Horizontal displacement (m)')
set(gcf,'color','white');
set(gca,'fontsize',14)
