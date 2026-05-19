% Bathe, Newmark, G-alpha & SAV/BDF
% 9-story building w/ a damper
clc; clear all; close all;


%% Input
problem_opt = 'NineStory_largedof';
TI_opt = 'TR';
solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient

Iternum = 10; 

ref_opt = 0; % 1: Yes / 0: No

%% Move directory, font option, add pathes
cd(problem_opt);
run('../etc/defaultfont.m')
run('../etc/addingpath.m')

%% Simulation
% System for test
Sys
dt = dta/mAB; dt_save = dt;

if ref_opt == 1
    Iternum = 1;
    dt_save = dt/10; dt = dt/1000;
end

% TI types for UTS
UTS_option

% Generate solutions using conventional MTS
save_freq = dt_save/dt;
ElapsedTime_all = [];
for rp = 1:Iternum
    [time_UTS,d_UTS,v_UTS,a_UTS,ElapsedTime] = ...
                TI_scheme(TI_typeA, ParaA,dt,T, ... % Type / parameters / time step size / total time
                Mfree,Cfree,Kfree, ... % Matrix
                Set_load,Load, ...% Force function
                d0,v0,a0, ... % initial conditions
                Nset_Save_d,Nset_Save_v,Nset_Save_a,solve_opt, save_freq);
    ElapsedTime_all{rp} = ElapsedTime;

    if rp == 1; rpmin_NN = rp; totalmin_NN = ElapsedTime_all{rp}.Total; end
    if ElapsedTime_all{rp}.Total < totalmin_NN; rpmin_NN = rp;totalmin = ElapsedTime_all{rp}.Total; end
end
ElapsedTime = ElapsedTime_all{rpmin_NN};

fprintf('**Elapsed Time for solving problems:\n');
fprintf('UTS - %f sec \n',ElapsedTime.Total);
ElapsedTime
fprintf('**')

if ref_opt == 1
    time_ref = time_UTS;    d_ref = d_UTS;    v_ref = v_UTS;    a_ref = a_UTS;    ElapsedTime_ref = ElapsedTime;
    save(strcat('Results_',force_type,'/Sol_',TI_opt,'_ref.mat'), ...
        'time_ref','d_ref','v_ref','a_ref','ElapsedTime_ref')
else
    save(strcat('Results_',force_type,'/Sol_',TI_opt,'.mat'), ...
        'time_UTS','d_UTS','v_UTS','a_UTS','ElapsedTime')
end

cd ..