%%%% Main file for ML-MTS
%%%% input: sequence / output: sequence
clc; clear; close all;


%% Input
problem_opt = 'NineStory_largedof';
solve_opt = 0; % 0-LU / 1-backslash / 2-preconditioned conjugate gradient

funcName = 'ML_MTS_L_order'; % ML_MTS_L_order / ML_MTS_L / ML_MTS_d / ML_MTS_v / ML_MTS_a / ML_MTS_x

MTS_opt = 'VC-TR';
Net_type = 'LSTM'; % LSTM / Transformer
Normal_opt = 'zscore'; % 'zerocenter' / 'zscore' / 'rescale-symmetric' / 'rescale-zero-one' / 'none'



Iternum = 10; 

%% Move directory, font option, add pathes
cd(problem_opt);
run('../etc/defaultfont.m')
run('../etc/addingpath.m')

%% Load network
switch funcName
    case {'ML_MTS_L_order','ML_MTS_L'}
        Choice_opt ='L_MTS';
    case 'ML_MTS_d'
        Choice_opt ='dI_MTS';
    case 'ML_MTS_v'
        Choice_opt ='vI_MTS';
    case 'ML_MTS_a'
        Choice_opt ='aI_MTS';
    case 'ML_MTS_x'
        Choice_opt ='xI_MTS';
end

load(strcat('Training/Network_',Net_type,'_',Choice_opt,'_',Normal_opt,'.mat'));

%% Simulation
% System for test
Sys
Initialization_MTS

% TI types for MTS
MTS_option

% Generate solutions using ML-MTS
ElapsedTime_all_NN = [];
for rp = 1:Iternum
    [time_dta_NN,time_dtb_NN,time_lambda_NN,da_history_NN,va_history_NN,aa_history_NN,db_history_NN,vb_history_NN,ab_history_NN,lambda_history_NN,ElapsedTime_NN] = ...
                feval(funcName,TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
                mAB,dta,T, ... % time ratio / time step size / total time
                Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
                NNnet, ... % Neural Network for Lagrange mutilpliers
                fext,Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
                da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
                Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt);
    ElapsedTime_all_NN{rp} = ElapsedTime_NN;

    if rp == 1; rpmin_NN = rp; totalmin_NN = ElapsedTime_all_NN{rp}.Total; end
    if ElapsedTime_all_NN{rp}.Total < totalmin_NN; rpmin_NN = rp;totalmin = ElapsedTime_all_NN{rp}.Total; end
end
ElapsedTime_NN = ElapsedTime_all_NN{rpmin_NN};

fprintf('**Elapsed Time for solving problems:\n');
fprintf('ML-MTS - %f sec \n',ElapsedTime_NN.Total);
ElapsedTime_NN
fprintf('**')

save(strcat('Results_',force_type,'/Sol_',funcName,'.mat'), ...
    'time_dta_NN','time_dtb_NN','time_lambda_NN','da_history_NN','va_history_NN','aa_history_NN','db_history_NN','vb_history_NN','ab_history_NN','lambda_history_NN','ElapsedTime_NN')

cd ..