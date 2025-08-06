% Generate trainning set from solution using conventional MTS method
[Freq,P1] = FFT1side(time_lambda,fext(time_lambda));
[pks,locs] = findpeaks(abs(P1), 'SortStr', 'descend', 'NPeaks', Nffreq);
if length(pks) < Nffreq; error(strcat('Nffreq should be <= ',num2str(length(pks)))); end
x_Train = [pks; 2*pi*Freq(locs)];
L_Train = lambda_history(1:end,:);
T_array = time_lambda;