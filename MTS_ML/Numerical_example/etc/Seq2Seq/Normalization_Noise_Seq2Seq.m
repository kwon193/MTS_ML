% Normalization (mean=0, std=1)
switch Normal_opt
    case 'zerocenter'
        muX = mean(x_Train,[1,3]);            sigmaX = ones(1,size(x_Train,2));
        muL = mean(L_Train,[1,3]);            sigmaL = ones(1,size(L_Train,2));
    case 'zscore'
        muX = mean(x_Train,[1,3]);            sigmaX = std(x_Train,0,[1,3]);
        muL = mean(L_Train,[1,3]);            sigmaL = std(L_Train,0,[1,3]);
    case 'rescale-symmetric'
        muX = (max(x_Train,[],[1,3]) + min(x_Train,[],[1,3]))/2;            sigmaX = (max(x_Train,[],[1,3]) - min(x_Train,[],[1,3]))/2; 
        muL = (max(L_Train,[],[1,3]) + min(L_Train,[],[1,3]))/2;            sigmaL = (max(L_Train,[],[1,3]) - min(L_Train,[],[1,3]))/2;
    case 'rescale-zero-one'        
        muX = min(x_Train,[],[1,3]);            sigmaX = max(x_Train,[],[1,3]) - min(x_Train,[],[1,3]); 
        muL = min(L_Train,[],[1,3]);            sigmaL = max(L_Train,[],[1,3]) - min(L_Train,[],[1,3]); 
    case 'none'
        muX = zeros(1,size(x_Train,2)); sigmaX = ones(1,size(x_Train,2));
        muL = zeros(1,size(L_Train,2)); sigmaL = ones(1,size(L_Train,2));
end
maxL = 1;
x_Train = (x_Train - muX) ./sigmaX;
L_Train = (L_Train - muL) ./sigmaL;
L_Train = L_Train/maxL;

NNnet.muX = muX;    NNnet.sigmaX = sigmaX;
NNnet.muL = muL;    NNnet.sigmaL = sigmaL;
NNnet.max = maxL;
        
% Noise
if Noise_opt
    x_Train = x_Train.*(1+(2*rand(size(x_Train))-1)/100*Noise_int);
    L_Train = L_Train.*(1+(2*rand(size(L_Train))-1)/100*Noise_int);
end