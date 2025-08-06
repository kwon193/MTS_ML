% Training NN
Train_NN
% Compare results
Y_Valid = forward(net,x_Valid);
NNnet.net = net; 

wd = Y_Valid(0*NumFreq+(1:NumFreq),:);
w0 = Y_Valid(1*NumFreq+(1:NumFreq),:);
wf = Y_Valid(2*NumFreq+(1:NumFreq),:);
Ad = Y_Valid(3*NumFreq+0*NumFreq*nIdof+(1:NumFreq*nIdof),:);
Bd = Y_Valid(3*NumFreq+1*NumFreq*nIdof+(1:NumFreq*nIdof),:);
Af = Y_Valid(3*NumFreq+2*NumFreq*nIdof+(1:NumFreq*nIdof),:);
Bf = Y_Valid(3*NumFreq+3*NumFreq*nIdof+(1:NumFreq*nIdof),:);
LPred = dlarray(zeros(size(L_Valid)),"CBT");
for n = 1:NumFreq
    LPred = LPred + exp(-w0(n)*T_array).*(Ad(n:NumFreq:end,:).*sin(wd(n).*T_array)+Bd(n:NumFreq:end,:).*cos(wd(n).*T_array)) ...
            + Af(n:NumFreq:end,:).*sin(wf(n).*T_array)+Bf(n:NumFreq:end,:).*cos(wf(n).*T_array);
end
loss = l2loss(LPred,L_Valid);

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

