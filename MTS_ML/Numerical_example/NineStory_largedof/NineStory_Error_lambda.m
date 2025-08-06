% error for 9-story building
clc; clear all; close all;
addpath('../../../Time_Stepping');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

ref1file = 'ref_sol_STS_Elcentro.mat';

switch 1
    case 1
        folername = 'Results_DataSet1_Network1_SAV0_Noise0_AlgML';
        filename = strcat(folername,'/NineStory_largedof_Network1_20250515_082610_');
        gain = 1;
end

%%
load(ref1file);
lambda_ref_1 = gain*lambda_history_ref;
den_lambda = (max(max(abs(lambda_ref_1)))-min(min(abs(lambda_ref_1))));

%%
load(strcat(filename,'Data_MTS_VC'));
lambda_history_VC = lambda_history;
MaxErr_A = [max(max(abs(lambda_history_VC - (interp1(time_dta_ref,lambda_ref_1,time_dta,'linear','extrap')))))];
AvgErr = [sum(sum(abs(lambda_history_VC - (interp1(time_dta_ref,lambda_ref_1,time_dta,'linear','extrap')))))];
AvgErr_A = AvgErr/(numel(lambda_history_VC));
RelErr_VC = MaxErr_A./[den_lambda]*100;
AvgErr_VC = AvgErr_A./[den_lambda]*100;

load(strcat(filename,'Data_MTS_VCDC'));
lambda_history_VCDC = lambda_history;
MaxErr_A = [max(max(abs(lambda_history_VCDC - (interp1(time_dta_ref,lambda_ref_1,time_dta,'linear','extrap')))))];
AvgErr = [sum(sum(abs(lambda_history_VCDC - (interp1(time_dta_ref,lambda_ref_1,time_dta,'linear','extrap')))))];
AvgErr_A = AvgErr/(numel(lambda_history_VCDC));
RelErr_VCDC = MaxErr_A./[den_lambda]*100;
AvgErr_VCDC = AvgErr_A./[den_lambda]*100;

load(strcat(filename,'Data_MLMTS'));
MaxErr_A = [max(max(abs(lambda_history_NN - (interp1(time_dta_ref,lambda_ref_1,time_dtb_NN,'linear','extrap')))))];
AvgErr = [sum(sum(abs(lambda_history_NN - (interp1(time_dta_ref,lambda_ref_1,time_dtb_NN,'linear','extrap')))))];
AvgErr_A = AvgErr/(numel(lambda_history_NN));
RelErr_NN = MaxErr_A./[den_lambda]*100;
AvgErr_NN = AvgErr_A./[den_lambda]*100;


[RelErr_VC; RelErr_VCDC; RelErr_NN]
[AvgErr_VC; AvgErr_VCDC; AvgErr_NN]
