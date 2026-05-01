% error for 9-story building
clc; clear all; close all;
addpath('../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

ref1file = 'reference_sol_Elcentro_TI_GS4_scheme.mat';
ref2file = 'reference_sol_Kobe_TI_U0V0(0,1,0).mat';

switch 1
    case 1
        folername = 'Results_DataSet1_Network1_SAV0_Noise0_AlgML';
        filename = strcat(folername,'/NineStory_largedof_Network1_20250515_082610_');
        gain = 0.4;
    case 2
        folername = 'Results_DataSet8_Network1_SAV0_ForceSingle_Noise0_AlgML_Elcentro_Elcentro';
        gain = 1;
end

%%
load(ref1file);
d_ref_1 = gain*d_ref; v_ref_1 = gain*v_ref; a_ref_1 = gain*a_ref;
den_d = (max(max(abs(d_ref_1)))-min(min(abs(d_ref_1))));
den_v = (max(max(abs(v_ref_1)))-min(min(abs(v_ref_1))));
den_a = (max(max(abs(a_ref_1)))-min(min(abs(a_ref_1))));
% load(ref2file);
% Diff_ref = [max(max(abs((d_ref_1-d_ref))))/den_d, ...
%     max(max(abs((v_ref_1-v_ref))))/den_v, ...
%     max(max(abs((a_ref_1-a_ref))))/den_a]*100;
% rel difference (d,v,a): 1.5545e-8 %, 3.3919e-8 %, 5.1063e-4 %

load("Make_MK/FE2dB3-Beam-INP.mat");

S2WAdof = unique([3*S2WA-2 3*S2WA-1 3*S2WA]); S2WBdof = unique([3*S2WB-2 3*S2WB-1 3*S2WB]);
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));

d_ref_a = d_ref_1(:,S2WAdof); d_ref_b = d_ref_1(:,S2WBdof); 
v_ref_a = v_ref_1(:,S2WAdof); v_ref_b = v_ref_1(:,S2WBdof); 
a_ref_a = a_ref_1(:,S2WAdof); a_ref_b = a_ref_1(:,S2WBdof); 

%%
load(strcat('UTS_sol_Elcentro_TI_GS4_scheme.mat'));
d_UTS_1 = gain*d_UTS; v_UTS_1 = gain*v_UTS; a_UTS_1 = gain*a_UTS;
MaxErr = [max(max(abs(d_UTS_1 - (interp1(time_ref,d_ref_1,time_UTS))))), ...
    max(max(abs(v_UTS_1 - (interp1(time_ref,v_ref_1,time_UTS))))), ...
    max(max(abs(a_UTS_1 - (interp1(time_ref,a_ref_1,time_UTS)))))];
AvgErr = [sum(sum(abs(d_UTS_1 - (interp1(time_ref,d_ref_1,time_UTS))))), ...
    sum(sum(abs(v_UTS_1 - (interp1(time_ref,v_ref_1,time_UTS))))), ...
    sum(sum(abs(a_UTS_1 - (interp1(time_ref,a_ref_1,time_UTS)))))];
MaxErr_A = [max(MaxErr(1)), max(MaxErr(2)), max(MaxErr(3))];
AvgErr_A = AvgErr/(numel(d_UTS_1));
RelErr_UTS = MaxErr_A./[den_d, den_v, den_a]*100;
AvgErr_UTS = AvgErr_A./[den_d, den_v, den_a]*100;
Driftdisp_UTS = 0;

load(strcat(filename,'Data_MTS_VC'));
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

load(strcat(filename,'Data_MTS_VCDC'));
da_history_VCDC = da_history; db_history_VCDC = db_history;
va_history_VCDC = va_history; vb_history_VCDC = vb_history;
aa_history_VCDC = aa_history; ab_history_VCDC = ab_history;
MaxErr = [max(max(abs(da_history_VCDC - (interp1(time_ref,d_ref_a,time_dta))))), ...
    max(max(abs(db_history_VCDC - (interp1(time_ref,d_ref_b,time_dtb))))), ...
    max(max(abs(va_history_VCDC - (interp1(time_ref,v_ref_a,time_dta))))), ...
    max(max(abs(vb_history_VCDC - (interp1(time_ref,v_ref_b,time_dtb))))), ...
    max(max(abs(aa_history_VCDC - (interp1(time_ref,a_ref_a,time_dta))))), ...
    max(max(abs(ab_history_VCDC - (interp1(time_ref,a_ref_b,time_dtb)))))];
AvgErr = [sum(sum(abs(da_history_VCDC - (interp1(time_ref,d_ref_a,time_dta)))))+ ...
    sum(sum(abs(db_history_VCDC - (interp1(time_ref,d_ref_b,time_dtb))))), ...
    sum(sum(abs(va_history_VCDC - (interp1(time_ref,v_ref_a,time_dta)))))+ ...
    sum(sum(abs(vb_history_VCDC - (interp1(time_ref,v_ref_b,time_dtb))))), ...
    sum(sum(abs(aa_history_VCDC - (interp1(time_ref,a_ref_a,time_dta)))))+ ...
    sum(sum(abs(ab_history_VCDC - (interp1(time_ref,a_ref_b,time_dtb)))))];
MaxErr_A = [max(MaxErr(1:2)), max(MaxErr(3:4)), max(MaxErr(5:6))];
AvgErr_A = AvgErr/(numel(da_history)+numel(db_history));
RelErr_VCDC = MaxErr_A./[den_d, den_v, den_a]*100;
AvgErr_VCDC = AvgErr_A./[den_d, den_v, den_a]*100;
mAB = round((size(db_history_VCDC,1)-1)/(size(da_history_VCDC,1)-1));
Driftdisp_VCDC=max(max(abs(ca(Idoffree,doffreeA)*da_history_VCDC(1:2:end,:)'+cb(Idoffree,doffreeB)*db_history_VCDC(1:2*mAB:end,:)')))*100;

load(strcat(filename,'Data_MLMTS'));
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



[RelErr_UTS; RelErr_VC; RelErr_VCDC; RelErr_NN]
[AvgErr_UTS; AvgErr_VC; AvgErr_VCDC; AvgErr_NN]
[Driftdisp_UTS; Driftdisp_VC; Driftdisp_VCDC; Driftdisp_NN]

%%
node_re = find(abs(nodesB(:,1)-27.432)<1e-4 & abs(nodesB(:,2)-9.4488)<1e-4);
ind = 3*node_re-2;
tempp = zeros(3*size(nodesB,1),1); tempp(ind) = 1; tempp(dofspecB) = []; ind = find(tempp==1);

node_re_ = find(abs(nodes(:,1)-27.432)<1e-4 & abs(nodes(:,2)-9.4488)<1e-4);
ind_ = 3*node_re_-2;
tempp = zeros(3*size(nodes,1),1); tempp(ind_) = 1; tempp(dofspec) = []; ind_ = find(tempp==1);

scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');

plot(time_ref,d_ref_b(:,ind)*1e3,'k-','LineWidth',1.2); hold on
plot(time_UTS,d_UTS_1(:,ind_)*1e3,'g:','LineWidth',1.2)
plot(time_dtb,db_history_VC(:,ind)*1e3,'b-.','LineWidth',1.2)
% plot(time_dtb,db_history_VCDC(:,ind)*1e3,'k--','LineWidth',1.2)
plot(time_dtb_NN,db_history_NN(:,ind)*1e3,'r--','LineWidth',1.2)
legend('Reference','UTS','VC-MTS','VCDC-MTS','ML-assisted MTS','color','none','NumColumns',2)
legend('Reference','UTS','MTS','ML-MTS','color','none','NumColumns',2)
legend('boxoff')
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
set(gcf,'color','white');
set(gca,'fontsize',14)

%%
close all
scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');
yyaxis left
plot(time_ref,d_ref_b(:,ind)*1e3,'k-','LineWidth',1.2); hold on
plot(time_UTS,d_UTS_1(:,ind_)*1e3,'g:','LineWidth',1.2)
plot(time_dtb,db_history_VC(:,ind)*1e3,'b-.','LineWidth',1.2)
% plot(time_dtb,db_history_VCDC(:,ind)*1e3,'k--','LineWidth',1.2)
plot(time_dtb_NN,db_history_NN(:,ind)*1e3,'r--','LineWidth',1.2)
xlabel('Time (sec)'); ylabel('Horizontal displacement (mm)')
ylim([-0.1 0.05]*1300);

yyaxis right
hold on 
plot(time_dtb,100*abs(db_history_VC(:,ind)-interp1(time_ref,d_ref_b(:,ind),time_dtb))/den_d,'b-.','LineWidth',1.2)
% plot(time_dtb,100*abs(db_history_VCDC(:,ind)-interp1(time_ref,d_ref_b(:,ind),time_dtb))/den_d,'k--','LineWidth',1.2)
plot(time_dtb_NN,100*abs(db_history_NN(:,ind)-interp1(time_ref,d_ref_b(:,ind),time_dtb_NN))/den_d,'r--','LineWidth',1.2)
plot(time_UTS,100*abs(d_UTS_1(:,ind_)-interp1(time_ref,d_ref_b(:,ind),time_UTS))/den_d,'g:','LineWidth',1.2);
ylabel('Relative error (\%)')
set(gcf,'color','white');
set(gca,'fontsize',14)
ylim([0 0.1]*1000);

legend('Reference','UTS','VC-MTS','VCDC-MTS','ML-assisted MTS','color','none','NumColumns',2)
legend('Reference','UTS','MTS','ML-MTS','color','none','NumColumns',2)
legend('boxoff')

% set(gca,'YColor',[1 1 1])

ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

%%
scrsz = [80 80 1050 450];
figure('Position',scrsz,'color','white');

load('../etc/Earthquake/elcentro.mat');
data_history = e;
gain = 0.4;
data_history(2,:) = gain*data_history(2,:);
plot(data_history(1,:),data_history(2,:),'k','linewidth',0.8);
xlim([0 50]);
set(gca,'xcolor','none','ycolor','none');

%%
close all;
scrsz = [80 80 850 350];
figure('Position',scrsz,'color','white');
x = ["UTS", "MTS", "ML-MTS"];
y = [6.89, 3.61, 1.81];
b = bar(x(1),y(1),0.3,'FaceColor','g'); hold on;
xtips1 = b(1).XEndPoints;
ytips1 = b(1).YEndPoints;
lables1 = string(b(1).YData);
b = bar(x(2),y(2),0.3,'FaceColor','b'); hold on;
xtips2 = b(1).XEndPoints;
ytips2 = b(1).YEndPoints;
lables2 = string(b(1).YData);
b = bar(x(3),y(3),0.3,'FaceColor','r'); hold on;
xtips3 = b(1).XEndPoints;
ytips3 = b(1).YEndPoints;
lables3 = string(b(1).YData);
ylabel('Computational cost (sec)');
ylim([0 7.5]);

% text(xtips1,ytips1,lables1,'HorizontalAlignment','center','VerticalAlignment','bottom')
% text(xtips2,ytips2,lables2,'HorizontalAlignment','center','VerticalAlignment','bottom')
% text(xtips3,ytips3,lables3,'HorizontalAlignment','center','VerticalAlignment','bottom')



xapf = @(x,pos,xl) pos(3)*(x-min(xl))/diff(xl)+pos(1);                % 'x' Annotation Position Function
yapf = @(y,pos,yl) pos(4)*(y-min(yl))/diff(yl)+pos(2);                % 'y' Annotation Position Function
xl = xlim;
yl = ylim;
pos = gca().Position;
annotation('textarrow',[1 1]*0.51, yapf([ytips1, ytips2],pos,yl),'linewidth',1.2);
text(2+0.05,mean([ytips1,ytips2]),'1.9x','fontsize',14,'FontWeight', 'Bold')

annotation('textarrow',[1 1]*0.745-0.02, yapf([ytips1, ytips3],pos,yl),'linewidth',1.2);
text(3.05-0.1+0.05,mean([ytips1,ytips2]),'3.8x','fontsize',14,'FontWeight', 'Bold')

annotation('textarrow',[1 1]*0.745, yapf([ytips2, ytips3],pos,yl),'linewidth',1.2);
text(3.05+0.05,mean([ytips2,ytips3]),'2.0x','fontsize',14,'FontWeight', 'Bold')
%
plot([1,3.25],[1, 1]*ytips1,'k--','linewidth',1.2)
plot([2,3.25],[1, 1]*ytips2,'k--','linewidth',1.2)
%
set(gcf,'color','white');
set(gca,'fontsize',14)