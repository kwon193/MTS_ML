% Generate trainning set from solution using conventional MTS method

Nfreq = 5; % extract Nf main frequencies
FFT_real_info = [];
FFT_imag_info = [];

dt = time_lambda(2);        % Sampling period
Fs = 1/dt;                  % Sampling frequency
L = size(lambda_history,1); % Length of signal
if mod(L,2); L = L-1; lambda_history = lambda_history(1:end-1,:); time_lambda = time_lambda(1:end-1); end
Freq = Fs/L*(0:(L/2))';
for ind = 1:size(lambda_history,2)
    X =lambda_history(:,ind);    Y = fft(X);    P2 = (Y/L);
    P2_real = real(P2(1:L/2+1));    P2_imag = imag(P2(2:L/2));
    FFT_real_info = [FFT_real_info, P2_real];
    FFT_imag_info = [FFT_imag_info, P2_imag];

    % P2_ifft = [P2_real(1); P2_real(2:end-1)+P2_imag*1i; P2_real(L/2+1)];
    % P2_ifft = [P2_ifft; flip(conj(P2_ifft(2:end-1)))];

    % P1 = P2(1:L/2+1);    P1(2:end-1) = 2*P1(2:end-1);
    % FFT_info = [FFT_info; real(P1(1:end)), imag(P1(2:end-1))];
    % P2_ifft = [P1(1); P1(2:end-1)/2; P1(end); flip(conj(P1(2:end-1)))/2];   

    % X = ifft(P2_ifft*L);
    % t = (0:length(X)-1)'*dt;
    % figure; plot(time_lambda,lambda_history(:,ind),'-',t,X,'--');

end
