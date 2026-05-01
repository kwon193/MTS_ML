clear; close all; clc


rng(1);

%% Input
Choice_opt ='L_MTS'; % L_MTS / dI_MTS / vI_MTS / aI_MTS / xI_MTS
                     % d_UTS / v_UTS  / a_UTS  / x_UTS
Net_type = 'LSTM'; % LSTM / LSTM_simple / LSTM_Dense / LSTM_Dense_2~6 / LSTM_w_attention / Transformer

Normal_opt = 'zscore'; % 'zerocenter' / 'zscore' / 'rescale-symmetric' / 'rescale-zero-one' / 'none'

alpha = 0.8; % 80 % training / 20 % validation

% learning option
learnRate = 1e-3;
miniBatchSize = 128;
numEpochs = 10000;
Schedule = 'piecewise';
DropFactor = 0.1;
DropPeriod = 5000;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Load data
switch Choice_opt
    case 'L_MTS'
        load('../Data/MTS_Data_Random_MTS_VC-TR.mat');
        x_data = f_data;        y_data = L_data;
    case 'dI_MTS'
        load('../Data/MTS_Data_Random_MTS_VC-TR.mat');
        x_data = f_data;        y_data = dI_data;
    case 'vI_MTS'
        load('../Data/MTS_Data_Random_MTS_VC-TR.mat');
        x_data = f_data;        y_data = vI_data;
    case 'aI_MTS'
        load('../Data/MTS_Data_Random_MTS_VC-TR.mat');
        x_data = LSTM_Densef_data;        y_data = aI_data;
    case 'xI_MTS'
        load('../Data/MTS_Data_Random_MTS_VC-TR.mat');
        x_data = f_data;        y_data = [dI_data,vI_data,aI_data];
    case 'd_UTS'
        load('../Data/UTS_Data_f_Random_TI_GS4_scheme.mat'); load('../Data/UTS_Data_d_Random_TI_GS4_scheme.mat');
        x_data = f_data;        y_data = d_data;
    case 'v_UTS'
        load('../Data/UTS_Data_f_Random_TI_GS4_scheme.mat'); load('../Data/UTS_Data_v_Random_TI_GS4_scheme.mat');
        x_data = f_data;        y_data = v_data;
    case 'a_UTS'
        load('../Data/UTS_Data_f_Random_TI_GS4_scheme.mat'); load('../Data/UTS_Data_a_Random_TI_GS4_scheme.mat');
        x_data = f_data;        y_data = a_data;
    case 'x_UTS'
        load('../Data/UTS_Data_f_Random_TI_GS4_scheme.mat'); load('../Data/UTS_Data_d_Random_TI_GS4_scheme.mat');
        load('../Data/UTS_Data_v_Random_TI_GS4_scheme.mat'); load('../Data/UTS_Data_a_Random_TI_GS4_scheme.mat');
        x_data = f_data;        y_data = [d_data,v_data,a_data];
end

%% Normalization
switch Normal_opt
    case 'zerocenter'
        x_mu = mean(x_data,[1,3]);            x_sigma = ones(1,size(x_data,2));
        y_mu = mean(y_data,[1,3]);            y_sigma = ones(1,size(y_data,2));
    case 'zscore'
        x_mu = mean(x_data,[1,3]);            x_sigma = std(x_data,0,[1,3]);
        y_mu = mean(y_data,[1,3]);            y_sigma = std(y_data,0,[1,3]);
    case 'rescale-symmetric'
        x_mu = (max(x_data,[],[1,3]) + min(x_data,[],[1,3]))/2;            x_sigma = (max(x_data,[],[1,3]) - min(x_data,[],[1,3]))/2; 
        y_mu = (max(y_data,[],[1,3]) + min(y_data,[],[1,3]))/2;            y_sigma = (max(y_data,[],[1,3]) - min(y_data,[],[1,3]))/2;
    case 'rescale-zero-one'
        x_mu = min(x_data,[],[1,3]);            x_sigma = max(x_data,[],[1,3]) - min(x_data,[],[1,3]); 
        y_mu = min(y_data,[],[1,3]);            y_sigma = max(y_data,[],[1,3]) - min(y_data,[],[1,3]); 
    case 'none'
        x_mu = zeros(1,size(x_data,2)); x_sigma = ones(1,size(x_data,2));
        y_mu = zeros(1,size(y_data,2)); y_sigma = ones(1,size(y_data,2));
end
x_scale = 1./x_sigma;     x_trans = - x_mu./x_sigma;
y_scale = 1./y_sigma;     y_trans = - y_mu./y_sigma;

x_data = x_scale.*x_data + x_trans;  y_data = y_scale.*y_data + y_trans;

NNnet.x_scale = x_scale;    NNnet.x_trans = x_trans;
NNnet.y_scale = y_scale;    NNnet.y_trans = y_trans;

%% Seperate data into training and validation set
BatchSize = size(x_data,3);
inputSize = size(x_data,2);
OutputSize = size(y_data,2);

N_train = round(BatchSize*alpha);
N_valid = BatchSize - N_train;

indx = randperm(BatchSize,N_train);
indx2 = 1:BatchSize; indx2(indx) = [];
x_train = dlarray(x_data(:,:,indx),"TCB");
y_train = dlarray(y_data(:,:,indx),"TCB");
x_valid = dlarray(x_data(:,:,indx2),"TCB");
y_valid = dlarray(y_data(:,:,indx2),"TCB");

%% Network Architecture
switch Net_type
    case 'LSTM'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_simple'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 4;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_Dense'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        NumCellDense = [2];
        NumLayerDense = 1;
        actfuncDense = tanhLayer;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)];

        for ind = 1:NumLayerDense
            layers = [layers
                      fullyConnectedLayer(NumCellDense(ind),WeightsInitializer=ini_opt)
                      actfuncDense];
        end
        layers = [layers
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_Dense_2'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        NumCellDense = [2 2];
        NumLayerDense = 2;
        actfuncDense = tanhLayer;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)];

        for ind = 1:NumLayerDense
            layers = [layers
                      fullyConnectedLayer(NumCellDense(ind),WeightsInitializer=ini_opt)
                      actfuncDense];
        end
        layers = [layers
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_Dense_3'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        NumCellDense = [4];
        NumLayerDense = 1;
        actfuncDense = tanhLayer;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)];

        for ind = 1:NumLayerDense
            layers = [layers
                      fullyConnectedLayer(NumCellDense(ind),WeightsInitializer=ini_opt)
                      actfuncDense];
        end
        layers = [layers
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_Dense_4'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        NumCellDense = [4 2];
        NumLayerDense = 2;
        actfuncDense = tanhLayer;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)];

        for ind = 1:NumLayerDense
            layers = [layers
                      fullyConnectedLayer(NumCellDense(ind),WeightsInitializer=ini_opt)
                      actfuncDense];
        end
        layers = [layers
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_Dense_5'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        NumCellDense = [8 4 2];
        NumLayerDense = 3;
        actfuncDense = tanhLayer;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)];

        for ind = 1:NumLayerDense
            layers = [layers
                      fullyConnectedLayer(NumCellDense(ind),WeightsInitializer=ini_opt)
                      actfuncDense];
        end
        layers = [layers
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_Dense_6'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';
        NumCellDense = [16 8 4 2];
        NumLayerDense = 4;
        actfuncDense = tanhLayer;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)];

        for ind = 1:NumLayerDense
            layers = [layers
                      fullyConnectedLayer(NumCellDense(ind),WeightsInitializer=ini_opt)
                      actfuncDense];
        end
        layers = [layers
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'LSTM_w_attention'
        ExecutionEnvironmentOpt = 'auto';
    
        NumCell = 32;
        NumLayer = 5;
        actfunc = reluLayer;
        ini_opt = 'he';

        numHeads = 4;
        numKeyChannels = 32;
        
        %%
        net = dlnetwork;
        LSTMBlock = [lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                    actfunc];
        layers = [sequenceInputLayer(inputSize)];
        
        for ind = 1:NumLayer-1
            layers = [layers
                      LSTMBlock];
        end
        layers = [layers
                  lstmLayer(NumCell,OutputMode="sequence",InputWeightsInitializer=ini_opt)
                  selfAttentionLayer(numHeads,numKeyChannels,AttentionMask="causal") 
                  fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt)];
        net = addLayers(net,layers);
    case 'Transformer'
        numFeatures = inputSize;
        ExecutionEnvironmentOpt = 'cpu';
    
        numHeads = 4;
        numKeyChannels = 256;
        feedforwardHiddenSize = 512;
        modelHiddenSize = 256;
        maxSequenceLength = 1200;
        ini_opt = 'glorot';
    
        numHeads = 4;
        numKeyChannels = 32;
        feedforwardHiddenSize = 32*2;
        modelHiddenSize = 32;
        maxSequenceLength = 4096;
        ini_opt = 'he';
        dropout = 0.1;
    
        NumLayer = 2;
        
        decoderLayers = [ 
            sequenceInputLayer(numFeatures,Name="in")
            fullyConnectedLayer(modelHiddenSize,WeightsInitializer=ini_opt,Name="embedding")
            positionEmbeddingLayer(modelHiddenSize,maxSequenceLength,Name="position_embed") 
            additionLayer(2,Name="embed_add") 
            layerNormalizationLayer(Name="embed_norm") 
            selfAttentionLayer(numHeads,numKeyChannels,AttentionMask="causal") 
            dropoutLayer(dropout,Name="dropout")
            additionLayer(2,Name="attention_add") 
            layerNormalizationLayer(Name="attention_norm") 
            fullyConnectedLayer(feedforwardHiddenSize,WeightsInitializer=ini_opt) 
            geluLayer 
            fullyConnectedLayer(modelHiddenSize,WeightsInitializer=ini_opt) 
            additionLayer(2,Name="feedforward_add") 
            layerNormalizationLayer(Name="decoder1_norm")];
        for ind = 2:NumLayer
            decoderLayers = [
                decoderLayers
                selfAttentionLayer(numHeads,numKeyChannels,AttentionMask="causal") 
                dropoutLayer(dropout,Name=strcat("dropout",num2str(ind)))
                additionLayer(2,Name=strcat("attention",num2str(ind),"_add")) 
                layerNormalizationLayer(Name=strcat("attention",num2str(ind),"_norm")) 
                fullyConnectedLayer(feedforwardHiddenSize,WeightsInitializer=ini_opt) 
                geluLayer 
                fullyConnectedLayer(modelHiddenSize,WeightsInitializer=ini_opt) 
                additionLayer(2,Name=strcat("feedforward",num2str(ind),"_add")) 
                layerNormalizationLayer(Name=strcat("decoder",num2str(ind),"_norm"))];
        end
        decoderLayers = [ 
            decoderLayers
            fullyConnectedLayer(numFeatures,WeightsInitializer=ini_opt,Name="head")];
    
        net = dlnetwork(decoderLayers,Initialize=false);
        
        net = connectLayers(net,"embedding","embed_add/in2");
        net = connectLayers(net,"embed_norm","attention_add/in2");
        net = connectLayers(net,"attention_norm","feedforward_add/in2");
        for ind = 2:NumLayer
            net = connectLayers(net,strcat("decoder",num2str(ind-1),"_norm"),strcat("attention",num2str(ind),"_add/in2"));
            net = connectLayers(net,strcat("attention",num2str(ind),"_norm"),strcat("feedforward",num2str(ind),"_add/in2"));
        end
    
        layers = fullyConnectedLayer(OutputSize,WeightsInitializer=ini_opt,Name="fc");
        net = addLayers(net,layers);
        net = connectLayers(net,"head","fc");
        
        net = initialize(net);
end
% analyzeNetwork(net);

%% Train Network
options = trainingOptions("adam", ...
            MaxEpochs=numEpochs, ...
            SequencePaddingDirection="left", ...
            Shuffle="every-epoch", ...
            OutputNetwork = "best-validation", ...
            Plots="training-progress", ...
            MiniBatchSize=miniBatchSize, ...
            ValidationData = {x_valid,y_valid}, ...
            ValidationPatience = Inf, ...
            Verbose=false);
options.InitialLearnRate = learnRate;
options.LearnRateSchedule = Schedule;
options.LearnRateDropFactor = DropFactor;
options.LearnRateDropPeriod = DropPeriod;
options.ExecutionEnvironment = ExecutionEnvironmentOpt;
    
%% Show 
fprintf('Layers:\n')
net.Layers    

tic;
[net,info] = trainnet(x_train,y_train,net,"mse",options);
training_cost = toc;

%% Save
NNnet.net = net; NNnet.info = info; NNnet.cost = training_cost;
save(strcat('Network_',Net_type,'_',Choice_opt,'_',Normal_opt,'.mat'),'NNnet');
