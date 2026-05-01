%%%% Main file for ML-MTS
%%%% input: sequence / output: sequence
clc; clear; close all;


%% Input
problem_opt = 'NineStory_largedof';
funcName = 'ML_a'; % ML_d  / ML_v  / ML_a / ML_x

Net_type = 'LSTM'; % LSTM / Transformer
Normal_opt = 'zscore'; % 'zerocenter' / 'zscore' / 'rescale-symmetric' / 'rescale-zero-one' / 'none'

Iternum = 10; 

%% Move directory, font option, add pathes
cd(problem_opt);
run('../etc/defaultfont.m')
run('../etc/addingpath.m')

%% Load network
switch funcName
    case 'ML_d'
        Choice_opt ='d_UTS';
    case 'ML_v'
        Choice_opt ='v_UTS';
    case 'ML_a'
        Choice_opt ='a_UTS';
    case 'ML_x'
        Choice_opt ='x_UTS';
end

load(strcat('Training/Network_',Net_type,'_',Choice_opt,'_',Normal_opt,'.mat'));

%% Simulation
% System for test
Sys

dt = dta/mAB;
time_dt_NN = (0:dt:T)';
num_t = length(time_dt_NN)-1;
x_data = fext(time_dt_NN);

% Normalization for input
x_data = NNnet.x_scale.*x_data + NNnet.x_trans;

% Network
ElapsedTime_all_NN = [];
for rp = 1:Iternum
    tic;
    y_data = minibatchpredict(NNnet.net, NNnet.x_scale.*x_data + NNnet.x_trans, SequencePaddingDirection="left", ...
                UniformOutput=false,ExecutionEnvironment='auto');
    % Unnormalization for output
    y_data = (double(y_data{1}) - NNnet.y_trans)./NNnet.y_scale;
    ElapsedTime_NN.NN = toc;
    switch funcName
        case 'ML_d'
            d_history_NN = y_data;
            tic;
            v_history_NN = diff([zeros(1,n); d_history_NN])/dt;
            ElapsedTime_NN.v = toc;
            tic;
            a_history_NN = diff([zeros(1,n); v_history_NN])/dt;
            ElapsedTime_NN.a = toc;
            ElapsedTime_NN.Total = ElapsedTime_NN.NN + ElapsedTime_NN.v + ElapsedTime_NN.a;
        case 'ML_v'
            v_history_NN = y_data;
            tic;
            d_history_NN=cumtrapz(v_history_NN)*dt;
            ElapsedTime_NN.d = toc;
            tic;
            a_history_NN = diff([zeros(1,n); v_history_NN])/dt;
            ElapsedTime_NN.a = toc;
            ElapsedTime_NN.Total = ElapsedTime_NN.NN + ElapsedTime_NN.d + ElapsedTime_NN.a;
        case 'ML_a'
            a_history_NN = y_data;
            tic;
            v_history_NN=cumtrapz(a_history_NN)*dt;
            ElapsedTime_NN.v = toc;
            tic;
            d_history_NN=cumtrapz(v_history_NN)*dt;
            ElapsedTime_NN.d = toc;
            ElapsedTime_NN.Total = ElapsedTime_NN.NN + ElapsedTime_NN.v + ElapsedTime_NN.d;
        case 'ML_x'
            d_history_NN = y_data(:,1:n);
            v_history_NN = y_data(:,n+(1:n));
            a_history_NN = y_data(:,2*n+(1:n));
            ElapsedTime_NN.Total = ElapsedTime_NN.NN;
    end    
    ElapsedTime_all_NN{rp} = ElapsedTime_NN;

    if rp == 1; rpmin_NN = rp; totalmin_NN = ElapsedTime_all_NN{rp}.Total; end
    if ElapsedTime_all_NN{rp}.Total < totalmin_NN; rpmin_NN = rp;totalmin = ElapsedTime_all_NN{rp}.Total; end
end
ElapsedTime_NN = ElapsedTime_all_NN{rpmin_NN};


fprintf('**Elapsed Time for solving problems:\n');
fprintf('ML - %f sec \n',ElapsedTime_NN.Total);
ElapsedTime_NN
fprintf('**')

save(strcat('Results_',force_type,'/Sol_',funcName,'.mat'), ...
    'time_dt_NN','d_history_NN','v_history_NN','a_history_NN','ElapsedTime_NN')

