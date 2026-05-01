% Bathe, Newmark, G-alpha & SAV/BDF
clc; clear all; close all;


%% Input
problem_opt = 'ThreeDOF_3sub';
MTS_opt = 'VC-TR';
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

if ref_opt == 1
    Iternum = 1;
    dta = 1/500; mAB = 1; mAC = 1;
end

Initialization_MTS_3sub

% TI types for MTS
MTS_option_3sub

% Generate solutions using conventional MTS
ElapsedTime_all = [];
for rp = 1:Iternum
    [time_dta,time_dtb,time_dtc,time_lambda,da_history,va_history,aa_history,db_history,vb_history,ab_history,dc_history,vc_history,ac_history,lambda_history,ElapsedTime] = ...
                Coupling_TI_schemes_3sub(TI_typeA, TI_typeB, TI_typeC, ParaA, ParaB, ParaC, I, SAV, ... % Types / Parameters
                mAB,mAC,dta*nsub,T, ... % time ratio / time step size / total time
                Ma,Da,Ka,Mb,Db,Kb,Mc,Dc,Kc,ca,cb,cc, ... % Matrix
                Set_load_A,Load_A,Set_load_B,Load_B,Set_load_C,Load_C, ...% Force function
                da0,va0,aa0,db0,vb0,ab0,dc0,vc0,ac0,lambda0,fa0,fb0,fc0, ... % initial conditions
                Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_dc,Nset_Save_vc,Nset_Save_ac,Nset_Save_lambda,solve_opt,1,recomput_L);
    ElapsedTime_all{rp} = ElapsedTime;

    if rp == 1; rpmin_NN = rp; totalmin_NN = ElapsedTime_all{rp}.Total; end
    if ElapsedTime_all{rp}.Total < totalmin_NN; rpmin_NN = rp;totalmin = ElapsedTime_all{rp}.Total; end
end
ElapsedTime = ElapsedTime_all{rpmin_NN};

fprintf('**Elapsed Time for solving problems:\n');
fprintf('MTS - %f sec \n',ElapsedTime.Total);
ElapsedTime
fprintf('**')

if ref_opt == 1
    time_dta_ref = time_dta;
    time_dtb_ref = time_dtb;
    time_dtc_ref = time_dtc;
    time_lambda_ref = time_lambda;
    da_history_ref = da_history;
    va_history_ref = va_history;
    aa_history_ref = aa_history;
    db_history_ref = db_history;
    vb_history_ref = vb_history;
    ab_history_ref = ab_history;
    dc_history_ref = dc_history;
    vc_history_ref = vc_history;
    ac_history_ref = ac_history;
    lambda_history_ref = lambda_history;
    ElapsedTime_ref = ElapsedTime;
    save(strcat('Results_',force_type,'/Sol_',MTS_opt,'_ref.mat'), ...
    'time_dta_ref','time_dtb_ref','time_dtc_ref','time_lambda_ref','da_history_ref','va_history_ref','aa_history_ref','db_history_ref','vb_history_ref','ab_history_ref','dc_history_ref','vc_history_ref','ac_history_ref','lambda_history_ref','ElapsedTime_ref')
else
    save(strcat('Results_',force_type,'/Sol_',MTS_opt,'.mat'), ...
    'time_dta','time_dtb','time_dtc','time_lambda','da_history','va_history','aa_history','db_history','vb_history','ab_history','dc_history','vc_history','ac_history','lambda_history','ElapsedTime')
end


