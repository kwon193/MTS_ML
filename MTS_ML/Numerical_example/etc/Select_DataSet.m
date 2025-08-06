% How to select Data Set
rng(1)

fprintf('**Elapsed Time for training NN:\n');
switch DataSet_opt
    case 1 % Individual NN at dof - [vA,dA,vB,dB,aA,aB]^I_n / [alambda]^I_n
        SingleNN = 0;
        for idof = 1:nI
            % Training data set
            x_Train = [vIa1(:,idof),dIa1(:,idof),vIb1(:,idof),dIb1(:,idof),abarA(:,idof),abarB(:,idof)];
            L_Train = lambda1(:,idof)./MInode(idof);            
            % Nomralization & Noise
            Normalization_Noise_TrainDataSet
            % Plot occruance of training data set
            if Show_occurance_opt; Plotting_occurance; end
            % Training NN
            Train_NN
            % Compare results
            L_Test = predict(net,x_Train);
            NNnet.net(idof) = net; 
            [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN,idof,nI);
        end        
    case 2 % Individual NN at dof - [vA,dA,vB,dB,aA,aB]^I / [alambda-(CA*aA+CB*aB)]^I
        SingleNN = 0;
        for idof = 1:nI
            % Training data set
            x_Train = [vIa1(:,idof),dIa1(:,idof),vIb1(:,idof),dIb1(:,idof),abarA(:,idof),abarB(:,idof)];
            L_Train = alambda(:,idof) - (caI(idof)*abarA(:,idof) + cbI(idof)*abarB(:,idof));
            % Nomralization & Noise
            Normalization_Noise_TrainDataSet
            % Plot occruance of training data set
            if Show_occurance_opt; Plotting_occurance; end
            % Training NN
            Train_NN
            % Compare results
            L_Test = predict(net,x_Train);
            NNnet.net(idof) = net; 
            [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN,idof,nI);
        end
    case 3 % Single NN - [vA,dA,vB,dB,aA,aB]^I / [alambda-(CA*aA+CB*aB)]^I
        SingleNN = 1;
        x_Train = [vIa1(:),dIa1(:),vIb1(:),dIb1(:),abarA(:),abarB(:)];
        L_Train = alambda - (caI.*abarA' + cbI.*abarB')';
        L_Train = L_Train(:);
        % Nomralization & Noise
        Normalization_Noise_TrainDataSet
        % Plot occruance of training data set
        if Show_occurance_opt; Plotting_occurance; end
        % Training NN
        Train_NN
        % Compare results
        L_Test = predict(net,x_Train);        
        NNnet.net = net; 
        [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN);
    case 4  % Single NN - [d,v,a] / [a]
        SingleNN = 1;
        x_Train = [reshape(dabar_nnI(NNnet.dof_nIA_nnIA,:),[],1), reshape(vabar_nnI(NNnet.dof_nIA_nnIA,:),[],1), reshape(aabar_nI,[],1); 
                   reshape(dbbar_nnI(NNnet.dof_nIB_nnIB,:),[],1), reshape(vbbar_nnI(NNnet.dof_nIB_nnIB,:),[],1), reshape(abbar_nI,[],1)];
        L_Train = [reshape(aahat_nI,[],1); reshape(abhat_nI,[],1)];
        % Nomralization & Noise
        Normalization_Noise_TrainDataSet
        % Plot occruance of training data set
        if Show_occurance_opt; Plotting_occurance; end
        % Training NN
        Train_NN
        % Compare results
        L_Test = predict(net,x_Train);
        NNnet.net = net; 
        [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN);
    case 5 % Individual NN at dof - [vA,dA,vB,dB,aA,aB]^I_n [f]^N_{n+1} / [lambda]^I_{n+1}
        SingleNN = 0;
        for idof = 1:nI
            % Training data set
            if size(f1N,2)
                x_Train = [vIa0(:,idof),dIa0(:,idof),vIb0(:,idof),dIb0(:,idof),aIa0(:,idof),aIb0(:,idof),f1N];
            else
                x_Train = [vIa0(:,idof),dIa0(:,idof),vIb0(:,idof),dIb0(:,idof),aIa0(:,idof),aIb0(:,idof)];
            end
            L_Train = lambda1(:,idof);
            % Nomralization & Noise
            Normalization_Noise_TrainDataSet
            % Plot occruance of training data set
            if Show_occurance_opt; Plotting_occurance; end
            % Training NN
            Train_NN
            % Compare results
            L_Test = predict(net,x_Train);
            NNnet.net(idof) = net; 
            [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN,idof,nI);
        end
    case 6 % Individual NN at dof - [vA,dA,vB,dB,aA,aB,lambda]^I_n [f]^N_{n+1} / [lambda]^I_{n+1}
        SingleNN = 0;
        for idof = 1:nI
            % Training data set
            if size(f1N,2)
                x_Train = [vIa0(:,idof),dIa0(:,idof),vIb0(:,idof),dIb0(:,idof),aIa0(:,idof),aIb0(:,idof),lambda0(:,idof),f1N];
            else
                x_Train = [vIa0(:,idof),dIa0(:,idof),vIb0(:,idof),dIb0(:,idof),aIa0(:,idof),aIb0(:,idof),lambda0(:,idof)];
            end
            L_Train = lambda1(:,idof);
            % Nomralization & Noise
            Normalization_Noise_TrainDataSet
            % Plot occruance of training data set
            if Show_occurance_opt; Plotting_occurance; end
            % Training NN
            Train_NN
            % Compare results
            L_Test = predict(net,x_Train);
            NNnet.net(idof) = net; 
            [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN,idof,nI);
        end
    case 7 % Single NN at dof - [vA,dA,vB,dB,aA,aB]^A [lambda]^I_n [f]^N_{n+1} / [lambda]^I_{n+1}
        SingleNN = 1;
        if size(f1N,2)
            x_Train = [va0_A, da0_A, vb0_A, db0_A, aa0_A, ab0_A, lambda0, f1N];
        else
            x_Train = [va0_A, da0_A, vb0_A, db0_A, aa0_A, ab0_A, lambda0];
        end
        L_Train = lambda1;        
        % Nomralization & Noise
        Normalization_Noise_TrainDataSet
        % Plot occruance of training data set
        if Show_occurance_opt; Plotting_occurance; end
        % Training NN
        Train_NN
        % Compare results
        L_Test = predict(net,x_Train);
        NNnet.net = net; 
        [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN);
    case 8
        SingleNN = 1;
        x_Train = f1N;
        L_Train = lambda1;
        % Nomralization & Noise
        Normalization_Noise_TrainDataSet
        % Plot occruance of training data set
        if Show_occurance_opt; Plotting_occurance; end
        % Training NN
        Train_NN
        % Compare results
        L_Test = minibatchpredict(net,x_Train, ...
                SequencePaddingDirection="left", ...
                UniformOutput=false);
        L_Test = L_Test{1};
        NNnet.net = net; 
        [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN);
    case 9
        SingleNN = 1;
        x_Train = f1N;
        % L_Train = (vIa1+vIb1)/2;
        L_Train = (dIa1+dIb1)/2;
        % Nomralization & Noise
        Normalization_Noise_TrainDataSet
        % Plot occruance of training data set
        if Show_occurance_opt; Plotting_occurance; end
        % Training NN
        Train_NN
        % Compare results
        L_Test = minibatchpredict(net,x_Train, ...
                SequencePaddingDirection="left", ...
                UniformOutput=false);
        L_Test = L_Test{1};
        NNnet.net = net; 
        [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN);
    case 10 % Individual NN at dof - [vA,dA,vB,dB,aA,aB]^I_n / [v,d,aA,aB]^I_n
        SingleNN = 0;
        for idof = 1:nI
            % Training data set
            x_Train = [vIa1(:,idof),dIa1(:,idof),vIb1(:,idof),dIb1(:,idof),abarA(:,idof),abarB(:,idof)];
            L_Train = [dI(:,idof), vI(:,idof), aIa(:,idof), aIb(:,idof)];
            % Nomralization & Noise
            Normalization_Noise_TrainDataSet
            % Plot occruance of training data set
            if Show_occurance_opt; Plotting_occurance; end
            % Training NN
            Train_NN
            % Compare results
            L_Test = predict(net,x_Train);
            NNnet.net(idof) = net; 
            [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN,idof,nI);
        end
    
end

currentfig = findall(groot,'Tag','DEEPMONITOR_UIFIGURE');
if ~isempty(currentfig)
    if Save_TrainingProgess_opt
        savefig(currentfig,strcat(Save_folder_name,'TrainingProgress.fig'))
    end
end

NNnet.DataSet_opt = DataSet_opt;

if Check_NN_opt
    answer = questdlg("Continue?", "Continue?", "Yes","No","Yes");
    switch answer
        case 'Yes'
            delete(findall(0));
        case 'No'
            error('Need to imporve Network');
    end
else
    delete(findall(0));
end

fprintf('**\n\n');



function [rms,maxErr] = errorplot(L_Train,L_Test,Save_folder_name,Save_NNoutput_opt,SingleNN,idof,nI)
    if nargin <6; idof = NaN; nI = 1; end

    rms = norm(L_Train-L_Test)/norm(L_Train);
    maxErr = max(max(abs(L_Train-L_Test)))/(max(max(L_Test))-min(min(L_Test)))*100;
    if SingleNN == 0
        figure('Name',strcat('Compare predicted with trained data - Idof = ',num2str(idof)))
    else
        figure('Name',strcat('Compare predicted with trained data'))
    end
    plot(L_Train,L_Train,'k-',L_Train,L_Test,'r.')
    legend({'y=x','Predicted'},'location','best');
    title(strcat('rms = ',num2str(rms),' \& MaxErr = ',num2str(maxErr),'\%'))
    drawnow;

    if SingleNN == 0
        if Save_NNoutput_opt(idof)
            if nI==1
                saveas(gcf,strcat(Save_folder_name,'NNoutput.png'))
                saveas(gcf,strcat(Save_folder_name,'NNoutput.fig'))
            else
                saveas(gcf,strcat(Save_folder_name,'NNoutput_idof',num2str(idof),'.png'))
                saveas(gcf,strcat(Save_folder_name,'NNoutput_idof',num2str(idof),'.fig'))
            end
        end
    else
        if Save_NNoutput_opt(1)
            saveas(gcf,strcat(Save_folder_name,'NNoutput.png'))
            saveas(gcf,strcat(Save_folder_name,'NNoutput.fig'))
        end
    end


end