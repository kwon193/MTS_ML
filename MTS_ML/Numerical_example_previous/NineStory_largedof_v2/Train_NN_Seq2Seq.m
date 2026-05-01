%% Train NN
alpha = 0.8;
BatchSize = size(x_Train,3);
inputSize = size(x_Train,2);
OutputSize = size(L_Train,2);

indx = randperm(BatchSize,round(alpha*BatchSize));
indx2 = 1:BatchSize; indx2(indx) = [];
x_Valid = dlarray(x_Train(:,:,indx2),"TCB");
L_Valid = dlarray(L_Train(:,:,indx2),"TCB");
x = dlarray(x_Train(:,:,indx),"TCB");
L = dlarray(L_Train(:,:,indx),"TCB");


if Net_type == 1 % Deep LSTM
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
elseif Net_type == 2 % Transformer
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
analyzeNetwork(net);

%%
learnRate = 1e-3;
miniBatchSize = 128;
numEpochs = 10000;

options = trainingOptions("adam", ...
            MaxEpochs=numEpochs, ...
            SequencePaddingDirection="left", ...
            Shuffle="every-epoch", ...
            Plots="training-progress", ...
            MiniBatchSize=miniBatchSize, ...
            ValidationData = {x_Valid,L_Valid}, ...
            ValidationPatience = Inf, ...
            Verbose=false);
options.InitialLearnRate = learnRate;
options.LearnRateSchedule = 'piecewise';
options.LearnRateDropFactor = 0.1;
options.LearnRateDropPeriod = 5000;
options.ExecutionEnvironment = ExecutionEnvironmentOpt;
    
%%
fprintf('Layers:\n')
net.Layers    

fprintf('Elapsed time:\n')
tic;
net = trainnet(x,L,net,"mse",options);
toc;
