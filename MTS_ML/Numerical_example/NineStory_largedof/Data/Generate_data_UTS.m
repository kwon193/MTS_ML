% Bathe, Newmark, G-alpha & SAV/BDF
% 9-story building w/ a damper
clc; clear all; close all;
addpath('../../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient
loading_type = 'Random';
TI_opt = 'TR';
dt = 1/60; dt_save = 1/60;
T = 10; T_ini = 0;
N_Data = 1e3; % number of dataset
N_train = 800;
N_valid = 200;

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
load("../Make_MK/FE2dB3-NineStory-MCK.mat");

nn = length(doffree); % # of active DOF

d0 = zeros(nn,1); v0 = zeros(nn,1);

G = zeros(size(M,1),1); G(1:3:end,1) = 1;

Set_load = 1:nn; 

Nset_Save_d = (1:nn); Nset_Save_v = (1:nn); Nset_Save_a = (1:nn);

%%% Looping for Dataset
f_data = []; d_data = []; v_data = []; a_data = [];
for ind = 1:N_Data

    load_func = loading_function(loading_type);
    Load = @(t) -M(doffree,:)*G*load_func(t);


    f0 = sparse(length(d0),1); f0(Set_load) = Load(0);
    a0=Mfree\(f0 - Cfree*v0 - Kfree*d0);

    %% sol
    save_freq = dt_save/dt;
    
    switch TI_opt
        case 'TR'
            Newmark_gammaA = 0.5; Newmark_betaA = 0.25; Newmark_gammaB = 0.5; Newmark_betaB = 0.25;
            alphamA = 0; alphafA = 0; gammaA=Newmark_gammaA; betaA = Newmark_betaA;
            ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = betaA; ParaA.lambda4 = 1; ParaA.lambda5 = gammaA;
            ParaA.W1 = 1-alphafA; ParaA.W1L1 = 1-alphafA; ParaA.W2L2 = 0.5*(1-alphafA); ParaA.W3L3 = betaA*(1-alphafA); ParaA.W1L4 = 1-alphafA; ParaA.W2L5 = gammaA*(1-alphafA); ParaA.W1L6 = 1-alphamA;
            TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
        case 'U0V0'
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
    f_data(:,:,ind) = load_func(time_UTS);
    d_data(:,:,ind) = d_UTS;
    v_data(:,:,ind) = v_UTS;
    a_data(:,:,ind) = a_UTS;
end
f_data = single(f_data); d_data = single(d_data); v_data = single(v_data); a_data = single(a_data);
save(strcat('UTS_Data_f_',loading_type,'_TI_',TI_typeA,'.mat'),'-v7.3','f_data','dt','dt_save','ElapsedTime');
save(strcat('UTS_Data_d_',loading_type,'_TI_',TI_typeA,'.mat'),'-v7.3','d_data');
save(strcat('UTS_Data_v_',loading_type,'_TI_',TI_typeA,'.mat'),'-v7.3','v_data');
save(strcat('UTS_Data_a_',loading_type,'_TI_',TI_typeA,'.mat'),'-v7.3','a_data');



function ugddot = Earthquake(t,data_history)
    if t > data_history(1,end)
        ugddot = 0;
    else
        ugddot = interp1(data_history(1,:),data_history(2,:),t,'pchip');
    end
end