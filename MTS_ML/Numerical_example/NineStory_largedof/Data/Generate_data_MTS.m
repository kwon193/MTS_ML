% Bathe, Newmark, G-alpha & SAV/BDF
% 9-story building w/ a damper
clc; clear all; close all;
addpath('../../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient
loading_type = 'Random';
MTS_opt = 'VC-TR';
dta = 1/60; mAB = 1;
T = 10; T_ini = 0;
N_Data = 1e3; % number of dataset

rng(1)


%%% time-step size
% CD - dt_cr = 2/max(w) w/o damping
% lumped mass: dt_cr = 6.8092e-07;
%              dt = 1e-6: Converge
%              dt = 1.5e-6: Diverge
% HRZ mass: dt_cr = 0.0016;
% Consistent mass: dt_cr = 7.2301e-4;
% Kim's 4th explicit - dt_cr =  2.978/max(w) w/o damping
% lumped mass: dt_cr = 1.0139e-06
%              dt = 2e-10: Converge
%              dt = 4e-10: Diverge
% HRZ mass: dt_cr = 0.0024
% Consistent mass: dt_cr = 0.0011



%%% % 9-story building w/ a damper
load("../Make_MK/FE2dB3-Beam-INP.mat");

dofspecA = full(dofspecA); dofspecB = full(dofspecB);

GammaA = zeros(size(Ma,1),1); GammaA(1:3:end,1) = 1;
GammaB = zeros(size(Mb,1),1); GammaB(1:3:end,1) = 1;
MGammaA = Ma(doffreeA,:)*GammaA; MGammaB = Mb(doffreeB,:)*GammaB;

Ma = Ma(doffreeA,doffreeA); Da = Da(doffreeA,doffreeA); Ka = Ka(doffreeA,doffreeA); ca = ca(Idoffree,doffreeA); fa = fa(doffreeA);
Mb = Mb(doffreeB,doffreeB); Db = Db(doffreeB,doffreeB); Kb = Kb(doffreeB,doffreeB); cb = cb(Idoffree,doffreeB); fb = fb(doffreeB);
dofspecA = full(dofspecA); dofspecB = full(dofspecB);
S2WAdof = unique([3*S2WA-2 3*S2WA-1 3*S2WA]); S2WBdof = unique([3*S2WB-2 3*S2WB-1 3*S2WB]);
temp = zeros(length(doffreeA) + length(dofspecA),1); temp(Set_load_A) = 1; Set_load_A = find(temp(doffreeA));
temp = zeros(length(doffreeB) + length(dofspecB),1); temp(Set_load_B) = 1; Set_load_B = find(temp(doffreeB));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));

na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1); n = size(M,1);
[~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = [];
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode;
MInode = (MIanode.*MIbnode)./(MIanode+MIbnode);

MGammaAA = MGammaA(Adof_A); MGammaBB = MGammaB(Bdof_B);

Set_load_A = (1:na)'; Set_load_B = (1:nb)';
ParaA.Set_load_AA = (1:na-nI)'; ParaB.Set_load_BB = (1:nb-nI)';

d = 0*ones(na+nb-nI,1); v = zeros(na+nb-nI,1);
da0 = d(S2WAdof); va0 = v(S2WAdof); db0 = d(S2WBdof); vb0 = v(S2WBdof);

Nset_Save_da = 1:na; Nset_Save_va = 1:na; Nset_Save_aa = 1:na;
Nset_Save_db = 1:nb; Nset_Save_vb = 1:nb; Nset_Save_ab = 1:nb;
Nset_Save_lambda = 1:nI;


%%% Looping for Dataset
f_data = []; dI_data = []; vI_data = []; aI_data = []; L_data = [];
for ind = 1:N_Data

    load_func = loading_function(loading_type);
    Load_A = @(t) -MGammaA*load_func(t); Load_B = @(t) -MGammaB*load_func(t);
    ParaA.Load_AA = @(t) -MGammaAA*load_func(t);
    ParaB.Load_BB = @(t) -MGammaBB*load_func(t);
    fa0 = fa; fa0(Set_load_A) = Load_A(0);
    fb0 = fb; fb0(Set_load_B) = Load_B(0);

    aa0 = Ma\(fa0 - Da*va0 - Ka*da0); % This is a0A_bar
    ab0 = Mb\(fb0 - Db*vb0 - Kb*db0); % This is a0B_bar
    Y0A = Ma\(ca'); Y0B = Mb\(cb'); H = (ca*Y0A+cb*Y0B);
    lambdarhs = ca*aa0 + cb*ab0; lambda0 = H\lambdarhs;
    aa0 = aa0 -Y0A*lambda0; ab0 = ab0 - Y0B*lambda0;


    %% sol    
    run('../MTS_option.m');
    
    [time_dta,time_dtb,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,lambda_history,ElapsedTime] = ...
                Coupling_TI_schemes(TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
                mAB,dta*nsub,T, ... % time ratio / time step size / total time
                Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
                Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
                da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
                Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt,1,recomput_L);

    % interface
    dIa1 = (abs(ca)*da_history(1:end,:)')';
    dIb1 = (abs(cb)*db_history(1:mAB:end,:)')';
    dI_MTS = (dIa1+dIb1)/2;

    vIa1 = (abs(ca)*va_history(1:end,:)')';
    vIb1 = (abs(cb)*vb_history(1:mAB:end,:)')';
    vI_MTS = (vIa1+vIb1)/2;

    aIa1 = (abs(ca)*aa_history(1:end,:)')';
    aIb1 = (abs(cb)*ab_history(1:mAB:end,:)')';
    aI_MTS = (aIa1+aIb1)/2;

    f_data(:,:,ind) = load_func(time_dtb);
    L_data(:,:,ind) = lambda_history;
    dI_data(:,:,ind) = dI_MTS;
    vI_data(:,:,ind) = vI_MTS;
    aI_data(:,:,ind) = aI_MTS;
end
save(strcat('MTS_Data_',loading_type,'_MTS_',MTS_opt,'.mat'),'f_data','L_data','dI_data','vI_data','aI_data','dta','mAB','ElapsedTime');



function ugddot = Earthquake(t,data_history)
    if t > data_history(1,end)
        ugddot = 0;
    else
        ugddot = interp1(data_history(1,:),data_history(2,:),t,'pchip');
    end
end