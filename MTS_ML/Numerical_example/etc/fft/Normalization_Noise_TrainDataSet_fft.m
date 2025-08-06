% Normalization (mean=0, std=1)

switch Normal_opt
    case 'zerocenter'
        muX = mean((x_Train));            sigmaX = ones(1,size((x_Train),2));
        muL_real = mean((L_real_Train),[1,3]);            sigmaL_real = ones(1,size((L_real_Train),2));
        muL_imag = mean((L_imag_Train),[1,3]);            sigmaL_imag = ones(1,size((L_imag_Train),2));
    case 'zscore'
        muX = mean((x_Train));            sigmaX = std((x_Train),0);
        muL_real = mean((L_real_Train),[1,3]);            sigmaL_real = std((L_real_Train),0,[1,3]);
        muL_imag = mean((L_imag_Train),[1,3]);            sigmaL_imag = std((L_imag_Train),0,[1,3]);
    case 'rescale-symmetric'
        muX = (max((x_Train)) + min((x_Train)))/2;            sigmaX = (max((x_Train)) - min((x_Train)))/2; 
        muL_real = (max((L_real_Train),[],[1,3]) + min((L_real_Train),[],[1,3]))/2;            sigmaL_real = (max((L_real_Train),[],[1,3]) - min((L_Train),[],[1,3]))/2;
        muL_imag = (max((L_imag_Train),[],[1,3]) + min((L_imag_Train),[],[1,3]))/2;            sigmaL_imag = (max((L_imag_Train),[],[1,3]) - min((L_Train),[],[1,3]))/2;
    case 'rescale-zero-one'        
        muX = min((x_Train));            sigmaX = max((x_Train)) - min((x_Train)); 
        muL_real = min((L_real_Train),[],[1,3]);            sigmaL_real = max((L_real_Train),[],[1,3]) - min((L_real_Train),[],[1,3]); 
        muL_imag = min((L_imag_Train),[],[1,3]);            sigmaL_imag = max((L_imag_Train),[],[1,3]) - min((L_imag_Train),[],[1,3]); 
    case 'none'
        muX = zeros(1,size((x_Train),2)); sigmaX = ones(1,size((x_Train),2));
        muL_real = zeros(1,size((L_real_Train),2)); sigmaL_real = ones(1,size((L_real_Train),2));
        muL_imag = zeros(1,size((L_imag_Train),2)); sigmaL_imag = ones(1,size((L_imag_Train),2));
end
x_Train = (x_Train - muX)./sigmaX;
for n = 1:size(L_real_Train,2)
    L_real_Train(:,n,:) = (L_real_Train(:,n,:) - muL_real(n)) ./ sigmaL_real(n);
    L_imag_Train(:,n,:) = (L_imag_Train(:,n,:) - muL_imag(n)) ./ sigmaL_imag(n);
end

NNnet.muX = muX;    NNnet.sigmaX = sigmaX;
NNnet.muL_real = muL_real;    NNnet.sigmaL_real = sigmaL_real;
NNnet.muL_imag = muL_imag;    NNnet.sigmaL_imag = sigmaL_imag;
% without noise
