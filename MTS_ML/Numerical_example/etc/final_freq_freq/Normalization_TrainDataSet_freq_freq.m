% Normalization (mean=0, std=1)

switch Normal_opt
    case 'zerocenter'
        muL = mean(L_Train,[1,3]);            sigmaL = ones(1,size(L_Train,2));
    case 'zscore'
        muL = mean(L_Train,[1,3]);            sigmaL = std(L_Train,0,[1,3]);
    case 'rescale-symmetric'
        muL = (max(L_Train,[],[1,3]) + min(L_Train,[],[1,3]))/2;            sigmaL = (max(L_Train,[],[1,3]) - min(L_Train,[],[1,3]))/2;
    case 'rescale-zero-one'        
        muL = min(L_Train,[],[1,3]);            sigmaL = max(L_Train,[],[1,3]) - min(L_Train,[],[1,3]); 
    case 'none'
        muL = zeros(1,size(L_Train,2)); sigmaL = ones(1,size(L_Train,2));
end
for n = 1:size(x_Train,2)
    L_Train(:,:,n) = (L_Train(:,:,n) - muL) ./ sigmaL;
end

NNnet.muL = muL;    NNnet.sigmaL = sigmaL;
