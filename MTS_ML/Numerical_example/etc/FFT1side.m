function [Freq,P1] = FFT1side(T,X)
    dt = T(2);        % Sampling period
    Fs = 1/dt;        % Sampling frequency
    L = numel(T);    % Length of signal
    if mod(L,2)
        L = L-1; X = X(1:end-1);
    end
    Freq = Fs/L*(0:(L/2))';
    Y = fft(X);    P2 = (Y/L); 
    P1 = P2(1:L/2+1);    P1(2:end-1) = 2*P1(2:end-1);
end