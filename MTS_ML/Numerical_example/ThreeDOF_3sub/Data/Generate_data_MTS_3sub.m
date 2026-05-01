% Bathe, Newmark, G-alpha & SAV/BDF
% 3DOF
clc; clear all; close all;
addpath('../../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient
loading_type = 'Random';
MTS_opt = 'VC-TR';
dta = 1/50; mAB = 1; mAC = 1;
T = 10; T_ini = 0;
N_Data = 1e3; % number of dataset

rng(1)


%%% % 3DOF
load("../Make_MK/ThreeDOF-MCK_sub.mat");

Ma = Ma(doffreeA,doffreeA); Da = Da(doffreeA,doffreeA); Ka = Ka(doffreeA,doffreeA); ca = ca(Idoffree,doffreeA); fa = fa(doffreeA);
Mb = Mb(doffreeB,doffreeB); Db = Db(doffreeB,doffreeB); Kb = Kb(doffreeB,doffreeB); cb = cb(Idoffree,doffreeB); fb = fb(doffreeB);
Mc = Mc(doffreeC,doffreeC); Dc = Dc(doffreeC,doffreeC); Kc = Kc(doffreeC,doffreeC); cc = cc(Idoffree,doffreeC); fc = fc(doffreeC);
dofspecA = full(dofspecA); dofspecB = full(dofspecB); dofspecC = full(dofspecC);
S2WAdof = S2WA; S2WBdof = S2WB; S2WCdof = S2WC;
temp = zeros(length(doffreeA) + length(dofspecA),1); temp(Set_load_A) = 1; Set_load_A = find(temp(doffreeA));
temp = zeros(length(doffreeB) + length(dofspecB),1); temp(Set_load_B) = 1; Set_load_B = find(temp(doffreeB));
temp = zeros(length(doffreeB) + length(dofspecB),1); temp(Set_load_C) = 1; Set_load_C = find(temp(doffreeC));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WCdof) = 1; S2WCdof = find(temp(doffree));

na = size(Ma,1); nb = size(Mb,1); nc = size(Mc,1); nI = size(ca,1); n = size(Mfree,1);
[~,Idof_A] = find(ca); [~,Idof_B] = find(cb); [~,Idof_C] = find(cc);
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = []; Cdof_C = (1:nc)'; Cdof_C(Idof_C) = [];
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';  Mcnode = full(sum(Mc))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode; MIcnode = abs(cc)*Mcnode;
MInode = (MIanode.*MIbnode.*MIcnode)./(MIanode+MIbnode+MIcnode);

Set_load_A = [2]; Set_load_B = []; Set_load_C = [];

d = 0*ones(n,1); v = zeros(n,1);
da0 = d(S2WAdof); va0 = v(S2WAdof); db0 = d(S2WBdof); vb0 = v(S2WBdof); dc0 = d(S2WCdof); vc0 = v(S2WCdof);

Nset_Save_da = 1:na; Nset_Save_va = 1:na; Nset_Save_aa = 1:na;
Nset_Save_db = 1:nb; Nset_Save_vb = 1:nb; Nset_Save_ab = 1:nb;
Nset_Save_dc = 1:nc; Nset_Save_vc = 1:nc; Nset_Save_ac = 1:nc;
Nset_Save_lambda = 1:nI;


%%% Looping for Dataset
f_data = []; dI_data = []; vI_data = []; aI_data = []; L_data = [];
for ind = 1:N_Data

    load_func = loading_function(loading_type);
    Load_A = @(t) load_func(t); Load_B = @(t) load_func(t); Load_C = @(t) load_func(t);
    fa0 = fa; fa0(Set_load_A) = Load_A(0);
    fb0 = fb; fb0(Set_load_B) = Load_B(0);
    fc0 = fc; fc0(Set_load_C) = Load_C(0);

    aa0 = Ma\(fa0 - Da*va0 - Ka*da0); % This is a0A_bar
    ab0 = Mb\(fb0 - Db*vb0 - Kb*db0); % This is a0B_bar
    ac0 = Mc\(fc0 - Dc*vc0 - Kc*dc0); % This is a0C_bar
    Y0A = Ma\(ca'); Y0B = Mb\(cb'); Y0C = Mc\(cc'); H = (ca*Y0A+cb*Y0B+cc*Y0C);
    lambdarhs = ca*aa0 + cb*ab0 + cc*ac0; lambda0 = H\lambdarhs;
    aa0 = aa0 -Y0A*lambda0; ab0 = ab0 - Y0B*lambda0; ac0 = ac0 - Y0C*lambda0;


    %% sol    
    run('../MTS_option_3sub.m');
    
    [time_dta,time_dtb,time_dtc,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,dc_history,vc_history,ac_history,lambda_history,ElapsedTime] = ...
                Coupling_TI_schemes_3sub(TI_typeA, TI_typeB, TI_typeC, ParaA, ParaB, ParaC, I, SAV, ... % Types / Parameters
                mAB,mAC,dta*nsub,T, ... % time ratio / time step size / total time
                Ma,Da,Ka,Mb,Db,Kb,Mc,Dc,Kc,ca,cb,cc, ... % Matrix
                Set_load_A,Load_A,Set_load_B,Load_B,Set_load_C,Load_C, ...% Force function
                da0,va0,aa0,db0,vb0,ab0,dc0,vc0,ac0,lambda0,fa0,fb0,fc0, ... % initial conditions
                Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_dc,Nset_Save_vc,Nset_Save_ac,Nset_Save_lambda,solve_opt,1,recomput_L);
    % interface
    dIa1 = (abs(ca)*da_history(1:end,:)')';
    dIb1 = (abs(cb)*db_history(1:mAB:end,:)')';
    dIc1 = (abs(cc)*dc_history(1:mAC:end,:)')';
    dI_MTS = (dIa1+dIb1+dIc1)/2;

    vIa1 = (abs(ca)*va_history(1:end,:)')';
    vIb1 = (abs(cb)*vb_history(1:mAB:end,:)')';
    vIc1 = (abs(cc)*vc_history(1:mAC:end,:)')';
    vI_MTS = (vIa1+vIb1+vIc1)/2;

    aIa1 = (abs(ca)*aa_history(1:end,:)')';
    aIb1 = (abs(cb)*ab_history(1:mAB:end,:)')';
    aIc1 = (abs(cc)*ac_history(1:mAC:end,:)')';
    aI_MTS = (aIa1+aIb1+aIc1)/2;

    f_data(:,:,ind) = load_func(time_dtb);
    L_data(:,:,ind) = lambda_history;
    dI_data(:,:,ind) = dI_MTS;
    vI_data(:,:,ind) = vI_MTS;
    aI_data(:,:,ind) = aI_MTS;
end
save(strcat('MTS_Data_',loading_type,'_MTS_',MTS_opt,'.mat'),'f_data','L_data','dI_data','vI_data','aI_data','dta','mAB','mAC','ElapsedTime');



function ugddot = Earthquake(t,data_history)
    if t > data_history(1,end)
        ugddot = 0;
    else
        ugddot = interp1(data_history(1,:),data_history(2,:),t,'pchip');
    end
end
