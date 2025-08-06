%%%% Main file for ML-MTS
%%%% input: sequence / output: sequence
clc; clear; close all;


for DataSet_opt = [1]
for Net_type = [1]
for SAV_opt = [0]
for Noise_int = [0]
for Alg_opt = {'ML'}
    clearvars -except DataSet_opt Net_type SAV_opt Noise_int Alg_opt
    delete(findall(groot,'Tag','DEEPMONITOR_UIFIGURE'));

%% Input
Type_Prob = 'Metamaterial';

Training_sys_name = {'Train_Sys'};
Training_sys_name = repmat(Training_sys_name,1,200);

switch Type_Prob
    case {'NineStory','NineStory_largedof'}
        % % Net_type = 2;

        Modal_Sol_opt      = 0; % Compute modal solutions (1-Yes/0-No)
        Show_modal_Sol_opt = 0; % Show modal solutions (1-Yes/0-No)
        Show_MTS_Sol_opt   = 0; % Show MTS solutions (1-Yes/0-No)
        % % DataSet_opt        = ; % 1,2,3,4,5,6,7
        Noise_opt          = 1; % Consider noise in trainig data set (1-Yes/0-No)
        % % Noise_int          = 1; % Noise intensity (unit: percentage)
        Normal_opt         = 'zscore'; % Normalilzation (zerocenter, zscore, rescale-symmetric, rescale-zero-one, none)
        Show_occurance_opt = 0; % Show occurance of training data set (1-Yes/0-No)
        Check_NN_opt       = 0; % Want to check if NN is good or bad (1-Yes/0-No)
        pause_opt          = 0; % pause for plotting (1-Yes/0-No)

        Save_TrainingProgess_opt = 1;
        Save_NNoutput_opt        = ones(1,100);
        Save_Lambda_opt          = ones(1,100);
        Save_Disp_opt            = zeros(1,18000);
        % Save_Disp_opt([[10, 30, 50, 70, 90]*2-1, [10, 30, 50, 70, 90]*2]) = 1;
        Save_Vel_opt             = Save_Disp_opt;
        Save_Acc_opt             = Save_Disp_opt;
        Save_ComWin_opt          = 1;    
    case {'Metamaterial'}
        % % Net_type = 2;

        Modal_Sol_opt      = 0; % Compute modal solutions (1-Yes/0-No)
        Show_modal_Sol_opt = 0; % Show modal solutions (1-Yes/0-No)
        Show_MTS_Sol_opt   = 0; % Show MTS solutions (1-Yes/0-No)
        % % DataSet_opt        = ; % 1,2,3,4,5,6,7
        Noise_opt          = 1; % Consider noise in trainig data set (1-Yes/0-No)
        % % Noise_int          = 1; % Noise intensity (unit: percentage)
        Normal_opt         = 'zscore'; % Normalilzation (zerocenter, zscore, rescale-symmetric, rescale-zero-one, none)
        Show_occurance_opt = 0; % Show occurance of training data set (1-Yes/0-No)
        Check_NN_opt       = 0; % Want to check if NN is good or bad (1-Yes/0-No)
        pause_opt          = 0; % pause for plotting (1-Yes/0-No)

        Save_TrainingProgess_opt = 1;
        Save_NNoutput_opt        = ones(1,1000);
        Save_Lambda_opt          = ones(1,1000);
        Save_Disp_opt            = zeros(1,1800);
        % Save_Disp_opt([[10, 30, 50, 70, 90]*2-1, [10, 30, 50, 70, 90]*2]) = 1;
        Save_Vel_opt             = Save_Disp_opt;
        Save_Acc_opt             = Save_Disp_opt;
        Save_ComWin_opt          = 1;  
    case {'Metamaterial_beam'}
        % % Net_type = 2;

        Modal_Sol_opt      = 0; % Compute modal solutions (1-Yes/0-No)
        Show_modal_Sol_opt = 0; % Show modal solutions (1-Yes/0-No)
        Show_MTS_Sol_opt   = 0; % Show MTS solutions (1-Yes/0-No)
        % % DataSet_opt        = ; % 1,2,3,4,5,6,7
        Noise_opt          = 1; % Consider noise in trainig data set (1-Yes/0-No)
        % % Noise_int          = 1; % Noise intensity (unit: percentage)
        Normal_opt         = 'zscore'; % Normalilzation (zerocenter, zscore, rescale-symmetric, rescale-zero-one, none)
        Show_occurance_opt = 0; % Show occurance of training data set (1-Yes/0-No)
        Check_NN_opt       = 0; % Want to check if NN is good or bad (1-Yes/0-No)
        pause_opt          = 0; % pause for plotting (1-Yes/0-No)

        Save_TrainingProgess_opt = 1;
        Save_NNoutput_opt        = ones(1,1000);
        Save_Lambda_opt          = ones(1,1000);
        Save_Disp_opt            = zeros(1,1800);
        % Save_Disp_opt([[10, 30, 50, 70, 90]*2-1, [10, 30, 50, 70, 90]*2]) = 1;
        Save_Vel_opt             = Save_Disp_opt;
        Save_Acc_opt             = Save_Disp_opt;
        Save_ComWin_opt          = 1;  
end

% Folder name to save plotting: Results/'Type_Prob'_Network type'_'foldername'_
t = datetime; [h,m,s] = hms(t); Save_filename = strcat(num2str(yyyymmdd(t)),'_',num2str(h,'%.2d'),num2str(m,'%.2d'),num2str(round(s),'%.2d'));

SAV.option = SAV_opt;
% % Alg = 'ML'; % ML / ML_MTS
Alg = Alg_opt{1};

switch Alg
    case 'ML'
        if DataSet_opt == 1
            funcName = 'Coupling_TI_schemes_LSTM_order';
        elseif DataSet_opt == 2 || DataSet_opt == 3 || DataSet_opt == 4
            funcName = 'Coupling_TI_schemes_LSTM';
        end
    case 'ML_MTS'
        funcName = 'Coupling_TI_schemes_NN_ML_MTS';
end

%%
cd(Type_Prob)

Save_foldername = strcat('Results_DataSet',num2str(DataSet_opt),'_Network',num2str(Net_type), ...
                '_SAV',num2str(SAV.option),'_Noise',num2str(Noise_int),'_Alg',Alg); 
if ~exist(Save_foldername,'dir'); mkdir(Save_foldername); end
if isempty(Save_filename)
    Save_folder_name = strcat(Save_foldername,'/',Type_Prob,'_Network',num2str(Net_type),'_');
else
    Save_folder_name = strcat(Save_foldername,'/',Type_Prob,'_Network',num2str(Net_type),'_',Save_filename,'_');
end

run('../etc/defaultfont.m')
run('../etc/addingpath.m')

if Save_ComWin_opt; diary(strcat(Save_folder_name,'CommandWindow.txt')); end

%% Get Trained data
data_file_name = strcat('data_Seq2Seq_DataSet',num2str(DataSet_opt),'.mat');
if exist(data_file_name,'file')
    load(data_file_name)
    SingleNN=1;
else
    rng(1)
    if isscalar(Training_sys_name)
        Training_opt = 'Single';
        % System for training data
        Train_Sys
        
        % Generate solutions using conventional MTS
        Initialization_MTS
        
        Select_MTS

        % Modal solutions
        Modal_Sol
        
        % Plotting MTS solutions or Modal solutions
        Plotting_MTS_Modal
        
        % Generate training set from solutions using conventional MTS
        GenerateTrainingSet_Seq2Seq    
    else
        Training_opt = 'Multiple';
        x_Train_multi = [];            L_Train_multi = [];
        for sysind = 1:length(Training_sys_name)
            % System for training data
            run(Training_sys_name{sysind})
        
            % Generate solutions using conventional MTS
            Initialization_MTS
            
            Select_MTS

            % Generate training set from solutions using conventional MTS
            GenerateTrainingSet_Seq2Seq

            x_Train_multi(:,:,sysind) = x_Train;
            L_Train_multi(:,:,sysind) = L_Train;
        end
        x_Train = x_Train_multi;
        L_Train = L_Train_multi;            
    end
    save(data_file_name,'x_Train','L_Train','Training_opt');    
end

% Training NN
fprintf('**Elapsed Time for training NN:\n');
Training_Seq2Seq


%% Simulation
% System for validation
Sys
Initialization_MTS

% Generate solutions using conventional MTS
ElapsedTime_all = [];
ElapsedTime_NN_all = [];
Iternum = 10;
for rp = 1:Iternum
    Select_MTS
    
    % Generate solutions using ML-MTS
    [time_dta_NN,time_dtb_NN,time_lambda_NN,da_history_NN,va_history_NN,aa_history_NN,db_history_NN,vb_history_NN,ab_history_NN,lambda_history_NN,ElapsedTime_NN] = ...
                feval(funcName,TI_typeA, TI_typeB, ParaA, ParaB, I, SAV, ... % Types / Parameters
                mAB,dta,T, ... % time ratio / time step size / total time
                Ma,Da,Ka,Mb,Db,Kb,ca,cb, ... % Matrix
                NNnet, ... % Neural Network for Lagrange mutilpliers
                fext,Set_load_A,Load_A,Set_load_B,Load_B, ...% Force function
                da0,va0,aa0,db0,vb0,ab0,lambda0,fa0,fb0, ... % initial conditions
                Nset_Save_da,Nset_Save_va,Nset_Save_aa,Nset_Save_db,Nset_Save_vb,Nset_Save_ab,Nset_Save_lambda,solve_opt);
    ElapsedTime_all{rp} = ElapsedTime;
    ElapsedTime_all_NN{rp} = ElapsedTime_NN;

    if rp == 1; rpmin = rp; totalmin = ElapsedTime_all{rp}.Total; end
    if ElapsedTime_all{rp}.Total < totalmin; rpmin = rp;totalmin = ElapsedTime_all{rp}.Total; end
    if rp == 1; rpmin_NN = rp; totalmin_NN = ElapsedTime_all_NN{rp}.Total; end
    if ElapsedTime_all_NN{rp}.Total < totalmin_NN; rpmin_NN = rp;totalmin = ElapsedTime_all_NN{rp}.Total; end
end
ElapsedTime_all{rpmin}
ElapsedTime_all_NN{rpmin_NN}

fprintf('**Elapsed Time for solving problems:\n');
fprintf('Conventional MTS - %f sec \n',ElapsedTime.Total);
fprintf('ML-MTS - %f sec \n',ElapsedTime_NN.Total);
ElapsedTime
ElapsedTime_NN
fprintf('**')

save(strcat(Save_folder_name,'Network.mat'), ...
    'NNnet')

save(strcat(Save_folder_name,'Data_MTS_VC.mat'), ...
    'time_dta','time_dtb','time_lambda','da_history','va_history','aa_history','db_history','vb_history','ab_history','lambda_history','ElapsedTime')

save(strcat(Save_folder_name,'Data_MLMTS.mat'), ...
    'time_dta_NN','time_dtb_NN','time_lambda_NN','da_history_NN','va_history_NN','aa_history_NN','db_history_NN','vb_history_NN','ab_history_NN','lambda_history_NN','ElapsedTime_NN')

% Generate reference solutions using conventional MTS with small dt
ref_file_name = strcat('ref_sol_STS_',force_type,'.mat');
if exist(ref_file_name,'file')
    load(ref_file_name)
else
    dta_ref = dta/mAB/10;
    mAB_ref = 1;
    Select_MTS_ref
    save(ref_file_name,'time_lambda_ref','time_dtb_ref','time_dta_ref','da_history_ref','db_history_ref','va_history_ref','vb_history_ref','aa_history_ref','ab_history_ref','lambda_history_ref');
end


% Plotting MTS solutions or ML-MTS solutions with reference sol
Plotting_MTS_MLMTS_w_ref

%%
if Save_ComWin_opt; diary off; end

cd ..

end
end
end
end
end