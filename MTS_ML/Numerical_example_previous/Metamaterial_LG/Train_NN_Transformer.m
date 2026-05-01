%% Train NN
rng(1)
switch Training_opt
    case 'Single'
        inputSize = size(x_Train,2);
        OutputSize = size(L_Train,2);
    case 'Multiple'
        inputSize = size(x_Train{1},2);
        OutputSize = size(L_Train{1},2);
end

if Net_type == 1
    numFeatures = inputSize;
    numHeads = 4; 
    numKeyChannels = 256; 
    feedforwardHiddenSize = 512; 
    modelHiddenSize = 256; 
    maxSequenceLength = 1200;

    numKeyChannels = 32; 
    feedforwardHiddenSize = 32*2; 
    modelHiddenSize = 32; 
    
    decoderLayers = [ 
        sequenceInputLayer(numFeatures,Name="in")
        fullyConnectedLayer(modelHiddenSize,Name="embedding")
        positionEmbeddingLayer(modelHiddenSize,maxSequenceLength,Name="position_embed") 
        additionLayer(2,Name="embed_add") 
        layerNormalizationLayer(Name="embed_norm") 
        selfAttentionLayer(numHeads,numKeyChannels,AttentionMask="causal") 
        additionLayer(2,Name="attention_add") 
        layerNormalizationLayer(Name="attention_norm") 
        fullyConnectedLayer(feedforwardHiddenSize) 
        geluLayer 
        fullyConnectedLayer(modelHiddenSize) 
        additionLayer(2,Name="feedforward_add") 
        layerNormalizationLayer(Name="decoder1_norm") 
        selfAttentionLayer(numHeads,numKeyChannels,AttentionMask="causal") 
        additionLayer(2,Name="attention2_add") 
        layerNormalizationLayer(Name="attention2_norm") 
        fullyConnectedLayer(feedforwardHiddenSize) 
        geluLayer 
        fullyConnectedLayer(modelHiddenSize) 
        additionLayer(2,Name="feedforward2_add") 
        layerNormalizationLayer(Name="decoder2_norm") 
        fullyConnectedLayer(numFeatures,Name="head")];

    net = dlnetwork(decoderLayers,Initialize=false);
    
    net = connectLayers(net,"embedding","embed_add/in2");
    net = connectLayers(net,"embed_norm","attention_add/in2");
    net = connectLayers(net,"attention_norm","feedforward_add/in2");
    net = connectLayers(net,"decoder1_norm","attention2_add/in2");
    net = connectLayers(net,"attention2_norm","feedforward2_add/in2");

    layers = fullyConnectedLayer(OutputSize,'WeightsInitializer','he',Name="fc");
    net = addLayers(net,layers);
    net = connectLayers(net,"head","fc");
    
    net = initialize(net);
    
    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    maxEpochs = 100;
    miniBatchSize = 32;
    learningRate = 0.001;
    solver = 'adam';
    shuffle = 'every-epoch';
    gradientThreshold = 10;
    executionEnvironment = "auto"; % chooses local GPU if available, otherwise CPU
    
    options = trainingOptions(solver, ...
        'Plots','training-progress', ...
        'MaxEpochs', maxEpochs, ...
        'MiniBatchSize', miniBatchSize, ...
        'Shuffle', shuffle, ...
        'InitialLearnRate', learningRate, ...
        'GradientThreshold', gradientThreshold, ...
        'ValidationData', {x_Valid,L_Valid},...
        'ValidationPatience', Inf,...
        'ExecutionEnvironment', executionEnvironment);

    % analyzeNetwork(net)
end

fprintf('Layers:\n')
net.Layers    

fprintf('Elapsed time:\n')
tic;
net = trainnet(x_Train,L_Train,net,"mse",options);
toc;
