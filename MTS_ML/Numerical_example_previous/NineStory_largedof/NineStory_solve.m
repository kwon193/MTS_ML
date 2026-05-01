% Bathe, Newmark, G-alpha & SAV/BDF
% 9-story building w/ a damper
clc; clear all; close all;
addpath('../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient
force_type = 'Elcentro'; % 1: Elcentro / 2: Kobe / 3: Northrdg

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
load("Make_MK/FE2dB3-NineStory-MCK.mat");

nn = length(doffree); % # of active DOF


d0 = zeros(nn,1); v0 = zeros(nn,1);

T = 60; T_ini = 0;

switch force_type
    case 'Elcentro'
        load('../etc/Earthquake/elcentro.mat');
        data_history = e;
        gain = 1;
    case 'Kobe'
        load('../etc/Earthquake/kobe.mat');
        data_history = k;
        gain = 1;
    case 'Northrdg'
        load('../etc/Earthquake/northrdg.mat');
        data_history = n;
        gain = 1;
end

G = zeros(size(M,1),1); G(1:3:end,1) = 1;
Set_load = 1:nn; Load = @(t) -M(doffree,:)*G*gain*Earthquake(t,data_history);
Nset_Save_d = [1:nn]; Nset_Save_v = [1:nn]; Nset_Save_a = [1:nn];

f0 = sparse(length(d0),1); f0(Set_load) = Load(0);
a0=Mfree\(f0 - - Cfree*v0 - Kfree*d0);

%% sol
dt = 1/60; dt_save = 1/60;
save_freq = dt_save/dt;

switch 1
    case 1 % TR
        Newmark_gammaA = 0.5; Newmark_betaA = 0.25; Newmark_gammaB = 0.5; Newmark_betaB = 0.25;
                alphamA = 0; alphafA = 0; gammaA=Newmark_gammaA; betaA = Newmark_betaA;
                ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = betaA; ParaA.lambda4 = 1; ParaA.lambda5 = gammaA;
                ParaA.W1 = 1-alphafA; ParaA.W1L1 = 1-alphafA; ParaA.W2L2 = 0.5*(1-alphafA); ParaA.W3L3 = betaA*(1-alphafA); ParaA.W1L4 = 1-alphafA; ParaA.W2L5 = gammaA*(1-alphafA); ParaA.W1L6 = 1-alphamA;
                TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
    case 2 % U0V0(0,1,0)
        rhominA = 0; rhomaxA = 1; rhosA = 0;
        ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = 1/(1+rhominA)/(1+rhomaxA);
        ParaA.lambda4 = 1; ParaA.lambda5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA);
        ParaA.W1 = 1/(1+rhosA); ParaA.W1L1 = 1/(1+rhosA); ParaA.W2L2 = 1/2/(1+rhosA); ParaA.W3L3 = 1/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        ParaA.W1L4 = 1/(1+rhosA); ParaA.W2L5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA)/(1+rhosA); ParaA.W1L6 = (2+rhominA+rhomaxA+rhosA-rhominA*rhomaxA*rhosA)/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
end

[time_UTS,d_UTS,v_UTS,a_UTS,ElapsedTime] = ...
            TI_scheme(TI_typeA, ParaA,dt,T, ... % Type / parameters / time step size / total time
            Mfree,Cfree,Kfree, ... % Matrix
            Set_load,Load, ...% Force function
            d0,v0,a0, ... % initial conditions
            Nset_Save_d,Nset_Save_v,Nset_Save_a,solve_opt, save_freq);
save(strcat('UTS_sol_',force_type,'_TI_',TI_typeA,'.mat'),'time_UTS','d_UTS','v_UTS','a_UTS','dt','dt_save','ElapsedTime');

%% Reference sol (with small time-step)
dt_ref = 1e-6; dt_ref_save = 1e-4;
dt_ref = 1/60000; dt_ref_save = 1/600;
save_freq = dt_ref_save/dt_ref;

[time_ref,d_ref,v_ref,a_ref] = ...
            TI_scheme(TI_typeA, ParaA,dt_ref,T, ... % Type / parameters / time step size / total time
            Mfree,Cfree,Kfree, ... % Matrix
            Set_load,Load, ...% Force function
            d0,v0,a0, ... % initial conditions
            Nset_Save_d,Nset_Save_v,Nset_Save_a,solve_opt, save_freq);
save(strcat('reference_sol_',force_type,'_TI_',TI_typeA,'.mat'),'time_ref','d_ref','v_ref','a_ref','dt_ref','dt_ref_save');


function ugddot = Earthquake(t,data_history)
    if t > data_history(1,end)
        ugddot = 0;
    else
        ugddot = interp1(data_history(1,:),data_history(2,:),t,'pchip');
    end
end