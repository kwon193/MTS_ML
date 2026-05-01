% Training NN
Normalization_TrainDataSet_time_time
if Net_type == 1
    Train_NN_time_time
    NNnet.net = net; 
    [LPred] = forward(net,x_Valid);
elseif Net_type == 2
    x_Train_all = x_Train;
    L_Train_all = L_Train;
    for ind = 1:size(L_Train_all,2)
        x_Train = x_Train_all;
        L_Train = L_Train_all(:,ind,:);
        Train_NN_time_time
        L_Valid_all(:,ind,:) = L_Valid;
        [LPred(:,ind,:)] = forward(net,x_Valid);        
        NNnet(ind).net = net;         
    end    
end
LPred = dlarray(LPred,"BCT");
L_Valid_all = dlarray(L_Valid_all,"BCT");
loss = l2loss(LPred,L_Valid_all);
%%

%%
indbatch = 10;
indIdof = [1:10];
figure;
for id = 1:length(indIdof)
    time_pred = extractdata(LPred(id,indbatch,:)); time_pred = time_pred(:);
    time_Valid = extractdata(L_Valid_all(id,indbatch,:)); time_Valid = time_Valid(:);
    subplot(length(indIdof),1,id); plot(1:length(time_pred),time_Valid,'k',1:length(time_pred),time_pred,'r:')
end
%%

currentfig = findall(groot,'Tag','DEEPMONITOR_UIFIGURE');
if ~isempty(currentfig)
    if Save_TrainingProgess_opt
        savefig(currentfig,strcat(Save_folder_name,'TrainingProgress.fig'))
    end
end

NNnet(1).DataSet_opt = DataSet_opt;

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

