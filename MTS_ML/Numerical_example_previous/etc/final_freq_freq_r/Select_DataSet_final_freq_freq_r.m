% Training NN
Normalization_TrainDataSet_freq_freq_r

Train_NN_freq_freq_r
%%
NNnet.net = net; 
% Compare results
T = [0:1/200:3]';
clear LambdaPred Lambda_Valid
if Net_type == 1
    [LPred] = forward(net,x_Valid);
    % LPred=L_Valid;
    
    for ind = 1:nIdof
        AmpPred = LPred(1,ind,1,:); AmpPred = exp(AmpPred(:));
        PhasePred = LPred(2,ind,1,:); PhasePred = PhasePred(:);
        LambdaPred(:,ind) = sum(AmpPred'.*cos(2*pi*T*Freq_Train'+PhasePred'),2);
        [Freq,P1Pred] = FFT1side(T,LambdaPred(:,ind));
        Amp = L_Valid(1,ind,1,:); Amp = exp(Amp(:));
        Phase = L_Valid(2,ind,1,:); Phase = Phase(:);
        Lambda_Valid(:,ind) = sum(Amp'.*cos(2*pi*T*Freq_Train'+Phase'),2);
        [Freq,P1_Valid] = FFT1side(T,Lambda_Valid(:,ind));
        figure; subplot(2,1,1); plot(Freq,abs(P1_Valid),'k',Freq,abs(P1Pred),'r--')
        subplot(2,1,2); plot(T,Lambda_Valid(:,ind),'k',T,LambdaPred(:,ind),'r--')
    end

    % for ind = 1:nIdof
    %     fh = w0(1:Nhfreq)/2/pi.*(1+LPred(1:Nhfreq,ind));
    %     ff = x_Valid(1+Nffreq:end).*(1+LPred(Nhfreq+(1:Nffreq),ind));
    %     Amph = LPred(Nhfreq+Nffreq+(1:Nhfreq),ind);
    %     Ampf = LPred(2*Nhfreq+Nffreq+(1:Nffreq),ind);
    %     Phaseh = LPred(2*Nhfreq+2*Nffreq+(1:Nhfreq),ind);
    %     Phasef = LPred(3*Nhfreq+2*Nffreq+(1:Nffreq),ind);
    % 
    %     T = time_lambda;
    %     LambdaPred(:,ind) = sum(Amph'.*cos(2*pi*T*fh'+Phaseh'),2) + sum(Ampf'.*cos(2*pi*T*ff'+Phasef'),2);
    % end
    % ind=2; figure; plot(time_lambda,lambda_history(:,ind),T,LambdaPred(:,ind))
end


loss = l2loss(LPred,L_Valid);

%%
indbatch = 10;
indIdof = [1,2,3];
figure;
for id = 1:length(indIdof)
    Tdata = extractdata(T_array);
    Xdata = reshape(extractdata(L_Valid(indIdof(id),indbatch,:)),1,[]);
    XdataPred = reshape(extractdata(LPred(indIdof(id),indbatch,:)),1,[]);
    [Freq,P1] = FFT1side(Tdata,Xdata);
    [FreqPred,P1Pred] = FFT1side(Tdata,XdataPred);
    subplot(length(indIdof),2,2*(id)-1); plot(Tdata,Xdata,'k',Tdata,XdataPred,'r--')
    subplot(length(indIdof),2,2*(id)); plot(Freq,abs(P1),'k',FreqPred,abs(P1Pred),'r--')
end
[w0_; wf(1:Nffreq,indbatch)]./2/pi
sqrt(sum((XdataPred-Xdata).^2,"all")/sum((Xdata).^2,"all"))*100
%%
sqrt(sum((LPred-L_Valid).^2,"all")/sum((L_Valid).^2,"all"))*100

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

