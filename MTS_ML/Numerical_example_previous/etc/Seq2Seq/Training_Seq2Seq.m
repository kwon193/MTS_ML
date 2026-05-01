% Nomralization & Noise
Normalization_Noise_Seq2Seq
% Plot occruance of training data set
if Show_occurance_opt; Plotting_occurance_Seq2Seq; end
% Training NN
Train_NN_Seq2Seq
% Compare results
L_Test = predict(net,x);
NNnet.net = net; 
%%
Lext = extractdata(L); Lext = Lext(:);
Lext_Test = extractdata(L_Test); Lext_Test = Lext_Test(:);
[rms,maxErr] = errorplot(Lext,Lext_Test,Save_folder_name,Save_NNoutput_opt,SingleNN);
%%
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