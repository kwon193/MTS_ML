% Training NN
Normalization_TrainDataSet_freq_freq

Train_NN_freq_freq
%%
NNnet.net = net; 
% Compare results
if Net_type == 1
    [Yfreq_Valid,Ycoeff_Valid] = forward(net,x_Valid);
    w0_ = w0(1:Nhfreq);
    zetan_ = zetan(1:Nhfreq);
    
    wf = dlarray(x_Valid(Nffreq+1:end,:),"CB");
    wd = w0_.*abs(sqrt(1-zetan_.^2));
    zetaw0 = zetan_.*w0_;
    deltad = Yfreq_Valid(0*Nhfreq+(1:Nhfreq),:);
    delta0 = Yfreq_Valid(1*Nhfreq+(1:Nhfreq),:);
    deltaf = Yfreq_Valid(2*Nhfreq+(1:Nffreq),:);
    
    wf_cor = wf.*(1+deltaf);
    wd_cor = wd.*(1+deltad);
    zetaw0_cor = zetaw0.*(1+delta0);

    Ad = Ycoeff_Valid(0*Nhfreq*nIdof+(1:Nhfreq*nIdof),:);
    Bd = Ycoeff_Valid(1*Nhfreq*nIdof+(1:Nhfreq*nIdof),:);
    Af = Ycoeff_Valid(2*Nhfreq*nIdof+(1:Nffreq*nIdof),:);
    Bf = Ycoeff_Valid(2*Nhfreq*nIdof+Nffreq*nIdof+(1:Nffreq*nIdof),:);
    LPred = dlarray(zeros(size(L_Valid)),"CBT");
    for n = 1:Nhfreq
        LPred = LPred + exp(-zetaw0_cor(n,:).*T_array).*(Ad(n:Nhfreq:end,:).*sin(wd_cor(n,:).*T_array)+Bd(n:Nhfreq:end,:).*cos(wd_cor(n,:).*T_array));
    end
    for n = 1:Nffreq
        LPred = LPred + Af(n:Nffreq:end,:).*sin(wf_cor(n,:).*T_array)+Bf(n:Nffreq:end,:).*cos(wf_cor(n,:).*T_array);
    end
elseif Net_type == 2
    [Ycoeff_Valid] = forward(net,x_Valid);
    w0_ = w0(1:Nhfreq);
    zetan_ = zetan(1:Nhfreq);
    
    wf = dlarray(x_Valid(Nffreq+1:end,:),"CB");
    wd = w0_.*abs(sqrt(1-zetan_.^2));
    zetaw0 = zetan_.*w0_;
    
    wf_cor = wf;
    wd_cor = wd;
    zetaw0_cor = zetaw0;

    % Ad = Ycoeff_Valid(0*Nhfreq*nIdof+(1:Nhfreq*nIdof),:);
    % Bd = Ycoeff_Valid(1*Nhfreq*nIdof+(1:Nhfreq*nIdof),:);
    % Af = Ycoeff_Valid(2*Nhfreq*nIdof+(1:Nffreq*nIdof),:);
    % Bf = Ycoeff_Valid(2*Nhfreq*nIdof+Nffreq*nIdof+(1:Nffreq*nIdof),:);
    LPred = dlarray(zeros(size(L_Valid)),"CBT");
    ct = 0;
    tempp = dlarray(0);
    for n = 1:Nhfreq
        % LPred = LPred + exp(-zetaw0(n,:).*T_array).*(Ad(n:Nhfreq:end,:).*sin(wd_cor(n,:).*T_array)+Bd(n:Nhfreq:end,:).*cos(wd_cor(n,:).*T_array));
        LPred = LPred + exp(-zetaw0(n,:).*T_array).*(Ycoeff_Valid(ct+(1:nIdof),:).*sin(wd_cor(n,:).*T_array) ...
                                                    +Ycoeff_Valid(ct+nIdof+(1:nIdof),:).*cos(wd_cor(n,:).*T_array));
        tempp = tempp + Ycoeff_Valid(ct+nIdof+(1:nIdof),:);
        ct = ct + 2*nIdof;        
    end
    for n = 1:Nffreq
        % LPred = LPred + Af(n:Nffreq:end,:).*sin(wf_cor(n,:).*T_array)+Bf(n:Nffreq:end,:).*cos(wf_cor(n,:).*T_array);
        if n < Nffreq
            LPred = LPred + Ycoeff_Valid(ct+(1:nIdof),:).*sin(wf_cor(n,:).*T_array) ...
                           +Ycoeff_Valid(ct+nIdof+(1:nIdof),:).*cos(wf_cor(n,:).*T_array);
            tempp = tempp + Ycoeff_Valid(ct+nIdof+(1:nIdof),:);
            ct = ct + 2*nIdof;
        else
            LPred = LPred + Ycoeff_Valid(ct+(1:nIdof),:).*sin(wf_cor(n,:).*T_array) ...
                           +(-tempp).*cos(wf_cor(n,:).*T_array);
        end
    end
elseif Net_type == 3
    [Ycoeff_Valid,Yphase_Valid] = forward(net,x_Valid);
    w0_ = w0(1:Nhfreq);
    zetan_ = zetan(1:Nhfreq);
    
    wf = dlarray(x_Valid(Nffreq+1:end,:),"CB");
    wd = w0_.*abs(sqrt(1-zetan_.^2));
    zetaw0 = zetan_.*w0_;
    
    wf_cor = wf;
    wd_cor = wd;
    zetaw0_cor = zetaw0;

    Ad = Ycoeff_Valid(1:Nhfreq*nIdof,:);
    Af = Ycoeff_Valid(Nhfreq*nIdof+1:end,:);
    Phased = Yphase_Valid(1:Nhfreq*nIdof,:);
    Phasef = Yphase_Valid(Nhfreq*nIdof+1:end,:);
    LPred = dlarray(zeros(size(L_Valid)),"CBT");
    for n = 1:Nhfreq
        LPred = LPred + exp(-zetaw0(n,:).*T_array).*Ad(n:Nhfreq:end,:).*sin(wd_cor(n,:).*T_array + Phased(n:Nhfreq:end,:)*pi);
    end
    for n = 1:Nffreq
        LPred = LPred + Af(n:Nffreq:end,:).*sin(wf_cor(n,:).*T_array + Phasef(n:Nffreq:end,:)*pi);
    end

elseif Net_type == 4
    [Ycoeff_Valid,Yphase_Valid] = forward(net,x_Valid);
    w0_ = w0(1:Nhfreq);
    zetan_ = zetan(1:Nhfreq);
    
    wf = dlarray(x_Valid,"CB");
    wd = w0_.*abs(sqrt(1-zetan_.^2));
    zetaw0 = zetan_.*w0_;
    
    wf_cor = wf;
    wd_cor = wd;
    zetaw0_cor = zetaw0;

    Ad = Ycoeff_Valid(1:Nhfreq*nIdof,:);
    Af = Ycoeff_Valid(Nhfreq*nIdof+1:end,:);
    Phased = Yphase_Valid(1:Nhfreq*nIdof,:);
    Phasef = Yphase_Valid(Nhfreq*nIdof+1:end,:);
    LPred = dlarray(zeros(size(L_Valid)),"CBT");
    for n = 1:Nhfreq
        LPred = LPred + Ad(n:Nhfreq:end,:).*sin(wd_cor(n,:).*T_array + Phased(n:Nhfreq:end,:)*pi);
    end
    for n = 1:Nffreq
        LPred = LPred + Af(n:Nffreq:end,:).*sin(wf_cor(n,:).*T_array + Phasef(n:Nffreq:end,:)*pi);
    end
elseif Net_type == 5
    [Yfreq_Valid,Ycoeff_Valid_1,Ycoeff_Valid_2,Ycoeff_Valid_3] = forward(net,x_Valid);
    Ycoeff_Valid = [Ycoeff_Valid_1; Ycoeff_Valid_2; Ycoeff_Valid_3];
    w0_ = w0(1:Nhfreq);
    zetan_ = zetan(1:Nhfreq);
    
    wf = dlarray(x_Valid(Nffreq+1:end,:),"CB");
    wd = w0_.*abs(sqrt(1-zetan_.^2));
    zetaw0 = zetan_.*w0_;
    deltad = Yfreq_Valid(0*Nhfreq+(1:Nhfreq),:);
    delta0 = Yfreq_Valid(1*Nhfreq+(1:Nhfreq),:);
    deltaf = Yfreq_Valid(2*Nhfreq+(1:Nffreq),:);
    
    wf_cor = wf.*(1+deltaf);
    wd_cor = wd.*(1+deltad);
    zetaw0_cor = zetaw0.*(1+delta0);

    % Ad = Ycoeff_Valid(0*Nhfreq*nIdof+(1:Nhfreq*nIdof),:);
    % Bd = Ycoeff_Valid(1*Nhfreq*nIdof+(1:Nhfreq*nIdof),:);
    % Af = Ycoeff_Valid(2*Nhfreq*nIdof+(1:Nffreq*nIdof),:);
    % Bf = Ycoeff_Valid(2*Nhfreq*nIdof+Nffreq*nIdof+(1:Nffreq*nIdof),:);
    LPred = dlarray(zeros(size(L_Valid)),"CBT");
    ct = 0;
    for n = 1:Nhfreq
        LPred = LPred + exp(-zetaw0(n,:).*T_array).*(Ycoeff_Valid(ct+(1:nIdof),:).*sin(wd_cor(n,:).*T_array) ...
                                                    +Ycoeff_Valid(ct+nIdof+(1:nIdof),:).*cos(wd_cor(n,:).*T_array));
        ct = ct + 2*nIdof;        
    end
    for n = 1:Nffreq
        LPred = LPred + Ycoeff_Valid(ct+(1:nIdof),:).*sin(wf_cor(n,:).*T_array) ...
                       +Ycoeff_Valid(ct+nIdof+(1:nIdof),:).*cos(wf_cor(n,:).*T_array);
        ct = ct + 2*nIdof;
    end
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

