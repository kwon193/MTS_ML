%%%% Main file for error propagation of predicted lambda in ML-MTS
%%%% problem_opt = 'ThreeDOF_3sub'
clc; clear; %close all;


%% Input
solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient
dta_list = 2.^(-9:-4);
% dta_list = 2.^(-5:-2);
% dta_list = 2.^(-10:-3);
%% Font option, add pathes
run('../Numerical_example/etc/defaultfont.m')
run('../Numerical_example/etc/addingpath.m')

%% Simulation
% System for test
Sys
Initialization_MTS_3sub

wf = pi; p0 = 1; T = 10;
fext = @(t) p0*sin(wf*t);

% Perturbed Lagrange multipliers
ratio = 0.05;
order = 3;  % order

% TI types for MTS
type_A_TI = 'TR'; type_B_TI = 'TR'; type_C_TI = 'TR';
% type_A_TI = 'TR'; type_B_TI = 'TR'; type_C_TI = 'Damped_Newmark';
% type_A_TI = 'TR'; type_B_TI = 'Damped_Newmark'; type_C_TI = 'TR';
switch type_A_TI
    case 'TR'
        Newmark_gammaA = 0.5; Newmark_betaA = 0.25;
    case 'CD'
        Newmark_gammaA = 0.5; Newmark_betaA = 0;
    case 'Damped_Newmark'
        Newmark_gammaA = 0.6; Newmark_betaA = 0.3025;
    case 'LA'
        Newmark_gammaA = 0.5; Newmark_betaA = 1/6;
    case 'rhoBathe'
        ParaA.rho = 0;
        ParaA.gamma = 2-sqrt(2);
    case 'rhoBathe_3rd'
        ParaA.rho = 1-sqrt(3);
        ParaA.gamma = 1+1/sqrt(3);
end
switch type_B_TI
    case 'TR'
        Newmark_gammaB = 0.5; Newmark_betaB = 0.25;
    case 'CD'
        Newmark_gammaB = 0.5; Newmark_betaB = 0;
    case 'Damped_Newmark'
        Newmark_gammaB = 0.6; Newmark_betaB = 0.3025;
    case 'LA'
        Newmark_gammaB = 0.5; Newmark_betaB = 1/6;
    case 'rhoBathe'
        ParaB.rho = 0;
        ParaB.gamma = 2-sqrt(2);
    case 'rhoBathe_3rd'
        ParaB.rho = 1-sqrt(3);
        ParaB.gamma = 1+1/sqrt(3);
end
switch type_C_TI
    case 'TR'
        Newmark_gammaC = 0.5; Newmark_betaC = 0.25;
    case 'CD'
        Newmark_gammaC = 0.5; Newmark_betaC = 0;
    case 'Damped_Newmark'
        Newmark_gammaC = 0.6; Newmark_betaC = 0.3025;
    case 'LA'
        Newmark_gammaC = 0.5; Newmark_betaC = 1/6;
    case 'rhoBathe'
        ParaC.rho = 0;
        ParaC.gamma = 2-sqrt(2);
    case 'rhoBathe_3rd'
        ParaC.rho = 1-sqrt(3);
        ParaC.gamma = 1+1/sqrt(3);
end

switch type_A_TI
    case {'TR','CD','Damped_Newmark','LA'}
        alphamA = 0; alphafA = 0; gammaA=Newmark_gammaA; betaA = Newmark_betaA;
        ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = betaA; ParaA.lambda4 = 1; ParaA.lambda5 = gammaA;
        ParaA.W1 = 1-alphafA; ParaA.W1L1 = 1-alphafA; ParaA.W2L2 = 0.5*(1-alphafA); ParaA.W3L3 = betaA*(1-alphafA); ParaA.W1L4 = 1-alphafA; ParaA.W2L5 = gammaA*(1-alphafA); ParaA.W1L6 = 1-alphamA;
        TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
    case {'rhoBathe','rhoBathe_3rd'}
        TI_typeA = 'rhoBathe_scheme';
end
switch type_B_TI
    case {'TR','CD','Damped_Newmark','LA'}
        alphamB = 0; alphafB = 0; gammaB = Newmark_gammaB; betaB = Newmark_betaB;
        ParaB.lambda1 = 1; ParaB.lambda2 = 0.5; ParaB.lambda3 = betaB; ParaB.lambda4 = 1; ParaB.lambda5 = gammaB;
        ParaB.W1 = 1-alphafB; ParaB.W1L1 = 1-alphafB; ParaB.W2L2 = 0.5*(1-alphafB); ParaB.W3L3 = betaB*(1-alphafB); ParaB.W1L4 = 1-alphafB; ParaB.W2L5 = gammaB*(1-alphafB); ParaB.W1L6 = 1-alphamB;
        TI_typeB = 'GS4_scheme'; ParaB.p = 1;        ParaB.alphaf = ParaB.W1;        ParaB.g = 1;
    case {'rhoBathe','rhoBathe_3rd'}
        TI_typeB = 'rhoBathe_scheme';
end
switch type_C_TI
    case {'TR','CD','Damped_Newmark','LA'}
        alphamC = 0; alphafC = 0; gammaC = Newmark_gammaC; betaC = Newmark_betaC;
        ParaC.lambda1 = 1; ParaC.lambda2 = 0.5; ParaC.lambda3 = betaC; ParaC.lambda4 = 1; ParaC.lambda5 = gammaC;
        ParaC.W1 = 1-alphafC; ParaC.W1L1 = 1-alphafC; ParaC.W2L2 = 0.5*(1-alphafC); ParaC.W3L3 = betaC*(1-alphafC); ParaC.W1L4 = 1-alphafC; ParaC.W2L5 = gammaC*(1-alphafC); ParaC.W1L6 = 1-alphamC;
        TI_typeC = 'GS4_scheme'; ParaC.p = 1;        ParaC.alphaf = ParaC.W1;        ParaC.g = 1;
    case {'rhoBathe','rhoBathe_3rd'}
        TI_typeC = 'rhoBathe_scheme';
end

% time step
for idx_dta = 1:length(dta_list)
    dta = dta_list(idx_dta);
    dtb = dta / mAB;
    dtc = dta / mAB;


    %% Perturbed Lagrange multiplier
    time_mode = (0:dtc:T)';
    time_mode_b = (0:dtb:T)';
    time_mode_a = (0:dta:T)';
    [P,W] = eig(Kfree,Mfree);
    w = sqrt(diag(W));
    Ptvec = 3; wpvec = wf; Avec = p0;
    [ug_mode,ugdot_mode,ugddot_mode] = MDOF_exact(time_mode,w,P,d0,v0,Avec,wpvec,Ptvec);
    [ug_mode_b,ugdot_mode_b,ugddot_mode_b] = MDOF_exact(time_mode_b,w,P,d0,v0,Avec,wpvec,Ptvec);
    [ug_mode_a,ugdot_mode_a,ugddot_mode_a] = MDOF_exact(time_mode_a,w,P,d0,v0,Avec,wpvec,Ptvec);
    
    L_mode = (Mb*ugddot_mode(:,1:2)' + Db*ugdot_mode(:,1:2)' + Kb*ug_mode(:,1:2)')';
    L_mode = L_mode*(1+ratio*dta^order);
    %% Generate solutions using ML-MTS, but ML model is not used
    Set_load_C = 1; Load_C = @(t) -interp1(time_mode,L_mode(:,1),t,'linear','extrap');
    [time_dtc,dc,vc,ac,ElapsedTime] = ...
                    TI_scheme(TI_typeC, ParaC,dtc,T, ... % Type / parameters / time step size / total time
                    Mc,Dc,Kc, ... % Matrix
                    Set_load_C,Load_C, ...% Force function
                    dc0,vc0,ac0, ... % initial conditions
                    1,1,1,solve_opt);
    
    Set_load_B = [1]; Load_B = @(t) interp1(time_dtc, -(Mb(2,1)*ac' + Db(2,1)*vc' + Kb(2,1)*dc')',t,'linear','extrap') + interp1(time_mode, L_mode(:,2),t,'linear','extrap');
    [time_dtb,db,vb,ab,ElapsedTime] = ...
                    TI_scheme(TI_typeB, ParaB,dtb,T, ... % Type / parameters / time step size / total time
                    Mb(2,2),Db(2,2),Kb(2,2), ... % Matrix
                    Set_load_B,Load_B, ...% Force function
                    db0(2),vb0(2),ab0(2), ... % initial conditions
                    1,1,1,solve_opt);
    
    Set_load_A = [1]; Load_A = @(t) interp1(time_dtb, -(Ma(2,1)*ab' + Da(2,1)*vb' + Ka(2,1)*db')',t,'linear','extrap') + fext(t);
    [time_dta,da,va,aa,ElapsedTime] = ...
                    TI_scheme(TI_typeA, ParaA,dta,T, ... % Type / parameters / time step size / total time
                    Ma(2,2),Da(2,2),Ka(2,2), ... % Matrix
                    Set_load_A,Load_A, ...% Force function
                    da0(2),va0(2),aa0(2), ... % initial conditions
                    1,1,1,solve_opt);
    %% Error plot
    switch 1
        case 1
            eps_dc(idx_dta) = mean(abs(dc - ug_mode(:,1))) / (max(ug_mode(:,1)) - min(ug_mode(:,1)));
            eps_vc(idx_dta) = mean(abs(vc - ugdot_mode(:,1))) / (max(ugdot_mode(:,1)) - min(ugdot_mode(:,1)));
            eps_ac(idx_dta) = mean(abs(ac - ugddot_mode(:,1))) / (max(ugddot_mode(:,1)) - min(ugddot_mode(:,1)));
            
            eps_db(idx_dta) = mean(abs(db - ug_mode_b(:,2))) / (max(ug_mode_b(:,2)) - min(ug_mode_b(:,2)));
            eps_vb(idx_dta) = mean(abs(vb - ugdot_mode_b(:,2))) / (max(ugdot_mode_b(:,2)) - min(ugdot_mode_b(:,2)));
            eps_ab(idx_dta) = mean(abs(ab - ugddot_mode_b(:,2))) / (max(ugddot_mode_b(:,2)) - min(ugddot_mode_b(:,2)));
            
            eps_da(idx_dta) = mean(abs(da - ug_mode_a(:,3))) / (max(ug_mode_a(:,3)) - min(ug_mode_a(:,3)));
            eps_va(idx_dta) = mean(abs(va - ugdot_mode_a(:,3))) / (max(ugdot_mode_a(:,3)) - min(ugdot_mode_a(:,3)));
            eps_aa(idx_dta) = mean(abs(aa - ugddot_mode_a(:,3))) / (max(ugddot_mode_a(:,3)) - min(ugddot_mode_a(:,3)));
        case 2
            eps_dc(idx_dta) = sqrt(sum((dc - ug_mode(:,1)).^2) / sum(ug_mode(:,1).^2));
            eps_vc(idx_dta) = sqrt(sum((vc - ugdot_mode(:,1)).^2) / sum(ugdot_mode(:,1).^2));
            eps_ac(idx_dta) = sqrt(sum((ac - ugddot_mode(:,1)).^2) / sum(ugddot_mode(:,1).^2));
            
            eps_db(idx_dta) = sqrt(sum((db - ug_mode_b(:,2)).^2) / sum(ug_mode_b(:,2).^2));
            eps_vb(idx_dta) = sqrt(sum((vb - ugdot_mode_b(:,2)).^2) / sum(ugdot_mode_b(:,2).^2));
            eps_ab(idx_dta) = sqrt(sum((ab - ugddot_mode_b(:,2)).^2) / sum(ugddot_mode_b(:,2).^2));
            
            eps_da(idx_dta) = sqrt(sum((da - ug_mode_a(:,3)).^2) / sum(ug_mode_a(:,3).^2));
            eps_va(idx_dta) = sqrt(sum((va - ugdot_mode_a(:,3)).^2) / sum(ugdot_mode_a(:,3).^2));
            eps_aa(idx_dta) = sqrt(sum((aa - ugddot_mode_a(:,3)).^2) / sum(ugddot_mode_a(:,3).^2));
    end
end
%% Error plot
scrsz = [80 80 500 700]; % size of window for plotting
fig1=figure('Position',scrsz,'color','white');
% loglog(dta_list,eps_aa,'^--', 'linewidth',1.5,'markersize',12);
loglog(dta_list,eps_va,'^--', 'linewidth',1.5,'markersize',12); hold on;
loglog(dta_list,eps_da,'^--', 'linewidth',1.5,'markersize',12);
% loglog(dta_list,eps_ab,'s:', 'linewidth',1.5,'markersize',12);
loglog(dta_list,eps_vb,'s:', 'linewidth',1.5,'markersize',12);
loglog(dta_list,eps_db,'s:', 'linewidth',1.5,'markersize',12);
% loglog(dta_list,eps_ac,'o-', 'linewidth',1.5,'markersize',12);
loglog(dta_list,eps_vc,'o-', 'linewidth',1.5,'markersize',12);
loglog(dta_list,eps_dc,'o-', 'linewidth',1.5,'markersize',12);
legendcell = {'$E(v_1)$','$E(d_1)$','$E(v_2)$','$E(d_2)$','$E(v_3)$','$E(d_3)$'};
legend(legendcell,'Location','southeast','FontSize',25,'IconColumnWidth',18)
set(gca,'FontSize',25)
grid on
xlabel('$\Delta T$')
ylabel('Average simulation errors')
ylim([1e-8 1e-2])
%% Slope 1
x1 = 10^(-2); x2 = 10^(-2.8); x3 = x1;
y1 = 10^(-2.2-0.5); y2 = 10^(-3-0.5); y3 = y2;
h=plot([x1,x2], [y1, y2], 'k', 'linewidth',1.5);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
h=plot([x2,x3], [y1, y1], 'k', 'linewidth',1.5);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
h=plot([x2,x2], [y1, y2], 'k', 'linewidth',1.5);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
text(exp((log(x1)+log(x2))/2),exp(log(y1)*0.92),'1','FontSize',25)
text(exp(log(x2))*0.7,exp((log(y1)+log(y3))/2),'1','FontSize',25)
%% Slope 2
x1 = 10^(-2); x2 = 10^(-2.8); x3 = x2;
y1 = 10^(-6.8+1.6-0.5); y2 = 10^(-6.8-0.5); y3 = y1;
h=plot([x1,x2], [y1, y2], 'k', 'linewidth',1.5);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
h=plot([x1,x2], [y2, y2], 'k', 'linewidth',1.5);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
h=plot([x1,x1], [y1, y2], 'k', 'linewidth',1.5);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
text(exp((log(x1)+log(x2))/2),exp(log(y2)*1.02),'1','FontSize',25)
text(exp(log(x1))*1,exp((log(y1)+log(y2))/2),'2','FontSize',25)
%%
savefilename = strcat('Error_rate_',type_A_TI,'_',type_B_TI,'_',type_C_TI,'_purturbedL_ratio',num2str(ratio),'_order',num2str(order));
saveas(gcf,strcat(savefilename,'.fig'))
saveas(gcf,strcat(savefilename,'.png'))


%%
slope_dc = (log(eps_dc(1)) - log(eps_dc(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_vc = (log(eps_vc(1)) - log(eps_vc(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_ac = (log(eps_ac(1)) - log(eps_ac(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_db = (log(eps_db(1)) - log(eps_db(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_vb = (log(eps_vb(1)) - log(eps_vb(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_ab = (log(eps_ab(1)) - log(eps_ab(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_da = (log(eps_da(1)) - log(eps_da(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_va = (log(eps_va(1)) - log(eps_va(2))) / (log(dta_list(1)) - log(dta_list(2)));
slope_aa = (log(eps_aa(1)) - log(eps_aa(2))) / (log(dta_list(1)) - log(dta_list(2)));

Subdomain = {'A';'B';'C'};
TI_name = {type_A_TI; type_B_TI; type_C_TI};
slope_d = [slope_da; slope_db; slope_dc];
slope_v = [slope_va; slope_vb; slope_vc];
slope_a = [slope_aa; slope_ab; slope_ac];
T = table(Subdomain,TI_name,slope_d,slope_v,slope_a)