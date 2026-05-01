A = ls('*TrainingProgress.fig');
Len = 62;

spcind = find(isspace(A)==1);
NumCell = 2.^(1:length(spcind));
LossTrain = zeros(size(NumCell));
LossValid = zeros(size(NumCell));

for ind = 1:length(spcind)
    if ind == 1
        figname = A(1:spcind(ind)-1);
    elseif ind == length(spcind)
        figname = A(spcind(ind-1)+1:end-1);
    else
        figname = A(spcind(ind-1)+1:spcind(ind)-1);
    end
    fig1 = openfig(figname,'invisible');

    axObjs = fig1.Children;
    dataObjs = axObjs.Children;
    dataObjs = dataObjs.Children;
    dataObjs = dataObjs.Children;
    dataObjs = dataObjs(2).Children;
    LossValid(ind) = double(dataObjs(1).YData);
    LossTrain(ind) = double(dataObjs(3).YData);
    close(fig1);
end
figure; 
plot(NumCell,LossTrain,'ro-',NumCell,LossValid,'bs-');
title('2 LSTM layers + 1 FC layer')
legend('Training loss','Validation loss')
set(gca,'xscale','log','yscale','log','xtick',NumCell);
xlabel('Number of LSTM cells'); ylabel('Final loss for training');
saveas(gcf,'FinalLoss.png')
saveas(gcf,'FinalLoss.fig')