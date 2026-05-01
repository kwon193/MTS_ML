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

% x_Train = x_Train(1:80);
% L_Train = L_Train(1:80);

if Net_type == -1
    net = dlnetwork;
    LayerNum = 32;
    NumLSTMlayers = 5;
    ActFuncType   = reluLayer;    
    NumLSTMnetwork = 1;

    LSTMlayers = [lstmLayer(LayerNum,'InputWeightsInitializer','he')];
    blocklayer = [ActFuncType
                    lstmLayer(LayerNum,'InputWeightsInitializer','he')];
    for indd = 1:NumLSTMlayers-1
        LSTMlayers = [LSTMlayers
                      blocklayer];
    end    
    if NumLSTMnetwork~=1
        layers = [sequenceInputLayer(inputSize)
                 LSTMlayers
                 additionLayer(NumLSTMnetwork,Name="add")
                 fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
        net = addLayers(net,layers);

        for ind = 2:NumLSTMnetwork
            net = addLayers(net,LSTMlayers);
            if NumLSTMlayers ~= 1
                net = connectLayers(net,"sequenceinput",strcat("lstm_",num2str((ind-1)*NumLSTMlayers+1)));
                net = connectLayers(net,strcat("lstm_",num2str(ind*NumLSTMlayers)),strcat("add/in",num2str(ind)));
            else
                net = connectLayers(net,"sequenceinput",strcat("lstm_",num2str((ind-1)*NumLSTMlayers)));
                net = connectLayers(net,strcat("lstm_",num2str(ind*NumLSTMlayers-1)),strcat("add/in",num2str(ind)));
            end
        end
    else
        layers = [sequenceInputLayer(inputSize)
                 LSTMlayers
                 fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
        net = addLayers(net,layers);
    end
    
    net = initialize(net);

    analyzeNetwork(net)
    
    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=5000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;

    fprintf('Layers:\n')
    net.Layers    
    
    fprintf('Elapsed time:\n')
    tic;
    net = trainnet(x_Train,L_Train,net,"mse",options);
    toc;
elseif Net_type == -2
    net = dlnetwork;
    LayerNum = 2;
    NumLSTMlayers = 1;
    ActFuncType   = reluLayer;    
    NumLSTMnetwork = 3;

    LSTMlayers = [lstmLayer(LayerNum,'InputWeightsInitializer','he')];
    blocklayer = [ActFuncType
                    lstmLayer(LayerNum,'InputWeightsInitializer','he')];
    for indd = 1:NumLSTMlayers-1
        LSTMlayers = [LSTMlayers
                      blocklayer];
    end    
    if NumLSTMnetwork~=1
        layers = [sequenceInputLayer(inputSize)
                 LSTMlayers
                 additionLayer(NumLSTMnetwork,Name="add")
                 fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
        net = addLayers(net,layers);

        for ind = 2:NumLSTMnetwork
            net = addLayers(net,LSTMlayers);
            if NumLSTMlayers ~= 1
                net = connectLayers(net,"sequenceinput",strcat("lstm_",num2str((ind-1)*NumLSTMlayers+1)));
                net = connectLayers(net,strcat("lstm_",num2str(ind*NumLSTMlayers)),strcat("add/in",num2str(ind)));
            else
                net = connectLayers(net,"sequenceinput",strcat("lstm_",num2str((ind-1)*NumLSTMlayers)));
                net = connectLayers(net,strcat("lstm_",num2str(ind*NumLSTMlayers-1)),strcat("add/in",num2str(ind)));
            end
        end
    else
        layers = [sequenceInputLayer(inputSize)
                 LSTMlayers
                 fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
        net = addLayers(net,layers);
    end
    
    net = initialize(net);

    analyzeNetwork(net)
    
    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;

    fprintf('Layers:\n')
    net.Layers    
    
    fprintf('Elapsed time:\n')
    tic;
    net = trainnet(x_Train,L_Train,net,"mse",options);
    toc;
elseif Net_type == -3
    net = dlnetwork;
    LayerNum = 2;
    NumLSTMlayers = 1;
    ActFuncType   = reluLayer;    
    NumLSTMnetwork = 5;

    LSTMlayers = [lstmLayer(LayerNum,'InputWeightsInitializer','he')];
    blocklayer = [ActFuncType
                    lstmLayer(LayerNum,'InputWeightsInitializer','he')];
    for indd = 1:NumLSTMlayers-1
        LSTMlayers = [LSTMlayers
                      blocklayer];
    end    
    if NumLSTMnetwork~=1
        layers = [sequenceInputLayer(inputSize)
                 LSTMlayers
                 additionLayer(NumLSTMnetwork,Name="add")
                 fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
        net = addLayers(net,layers);

        for ind = 2:NumLSTMnetwork
            net = addLayers(net,LSTMlayers);
            if NumLSTMlayers ~= 1
                net = connectLayers(net,"sequenceinput",strcat("lstm_",num2str((ind-1)*NumLSTMlayers+1)));
                net = connectLayers(net,strcat("lstm_",num2str(ind*NumLSTMlayers)),strcat("add/in",num2str(ind)));
            else
                net = connectLayers(net,"sequenceinput",strcat("lstm_",num2str((ind-1)*NumLSTMlayers)));
                net = connectLayers(net,strcat("lstm_",num2str(ind*NumLSTMlayers-1)),strcat("add/in",num2str(ind)));
            end
        end
    else
        layers = [sequenceInputLayer(inputSize)
                 LSTMlayers
                 fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
        net = addLayers(net,layers);
    end
    
    net = initialize(net);

    analyzeNetwork(net)
    
    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;

    fprintf('Layers:\n')
    net.Layers    
    
    fprintf('Elapsed time:\n')
    tic;
    net = trainnet(x_Train,L_Train,net,"mse",options);
    toc;
elseif Net_type == 1
    OutputSize;
    net = dlnetwork;
    LayerNum = 2;
    ActFuncType   = reluLayer;
    LSTMlayers = [lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')];

    layers = [sequenceInputLayer(inputSize+OutputSize)
             LSTMlayers
             fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];
    net = addLayers(net,layers);

    for indd =1:size(x_Train,1)
        x_Train{indd} = [x_Train{indd}(2:end,:) L_Train{indd}(1:end-1,:)];
        L_Train{indd} = [L_Train{indd}(2:end,:)];
    end
    
    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;

    fprintf('Layers:\n')
    net.Layers    
    
    fprintf('Elapsed time:\n')
    tic;
    net = trainnet(x_Train,L_Train,net,"mse",options);
    toc;
elseif Net_type == 2
    LayerNum = 2^8;
    ActFuncType   = reluLayer;
    layers = [
        sequenceInputLayer(inputSize)
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];

    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;
elseif Net_type == 2.1
    LayerNum = 2^7;
    ActFuncType   = reluLayer;
    layers = [
        sequenceInputLayer(inputSize)
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];

    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;
elseif Net_type == 3
    LayerNum = 2^7;
    ActFuncType   = reluLayer;
    layers = [
        sequenceInputLayer(inputSize)
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];

    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;
elseif Net_type == 4
    LayerNum = 2^3;
    ActFuncType   = reluLayer;
    layers = [
        sequenceInputLayer(inputSize)
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        ActFuncType
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];

    indx = randperm(size(x_Train,1),round(0.2*size(x_Train,1)));
    indx2 = 1:size(x_Train,1); indx2(indx) = [];
    x_Valid = x_Train(indx);
    L_Valid = L_Train(indx);
    x_Train = x_Train(indx2);
    L_Train = L_Train(indx2);

    options = trainingOptions("adam", ...
                MaxEpochs=10000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                ValidationData= {x_Valid,L_Valid},...
                ValidationPatience = Inf,...
                Verbose=false);
    options.InitialLearnRate = 1e-3;
    options.LearnRateSchedule = 'piecewise';
    options.LearnRateDropFactor = 0.1;
    options.LearnRateDropPeriod = 5000;
elseif Net_type == 15
    LayerNum = 2^6;
    ActFuncType   = tanhLayer;
    layers = [
        sequenceInputLayer(inputSize)
        lstmLayer(LayerNum,'InputWeightsInitializer','he')
        lstmLayer(LayerNum/2,'InputWeightsInitializer','he')
        lstmLayer(LayerNum/2^2,'InputWeightsInitializer','he')
        fullyConnectedLayer(2,'WeightsInitializer','he')
        ActFuncType
        fullyConnectedLayer(OutputSize,'WeightsInitializer','he')];

    options = trainingOptions("adam", ...
                MaxEpochs=2000, ...
                SequencePaddingDirection="left", ...
                Shuffle="every-epoch", ...
                Plots="training-progress", ...
                Verbose=false);
end

NNnet.Net_type = Net_type;