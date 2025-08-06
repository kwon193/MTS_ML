% Generate trainning set from solution using conventional MTS method
[Freq,P1] = FFT1side(time_lambda,fext(time_lambda));
[pks,locs] = findpeaks(abs(P1), 'SortStr', 'descend', 'NPeaks', Nffreq);
if length(pks) < Nffreq; error(strcat('Nffreq should be <= ',num2str(length(pks)))); end
x_Train = [pks; Freq(locs)];

maxFreq = 100;

NumFreq = find(Freq<=maxFreq,1,'last');

Freq_Train = Freq(1:NumFreq);

L_Train = zeros(NumFreq,2,size(lambda_history,2));
for ind = 1:size(lambda_history,2)
    [~,P1] = FFT1side(time_lambda,lambda_history(:,ind));
    L_Train(:,1,ind) = log(abs(P1(1:NumFreq)));
    L_Train(:,2,ind) = angle(P1(1:NumFreq));

    % Amp = exp(L_Train(:,1,ind));
    % Phase = L_Train(:,2,ind);
    % 
    % LambdaPred(:,ind) = sum(Amp'.*cos(2*pi*time_lambda*Freq_Train'+Phase'),2);
    % [~,P1Pred] = FFT1side(time_lambda,LambdaPred(:,ind));
    % figure; subplot(2,1,1); plot(Freq,abs(P1),Freq,abs(P1Pred))
    % subplot(2,1,2); plot(time_lambda,lambda_history(:,ind),'k',time_lambda,LambdaPred(:,ind),'r:')
end
