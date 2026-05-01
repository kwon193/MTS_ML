% Normalization (mean=0, std=1)

switch Normal_opt
    case 'zerocenter'
        mux = mean(x_Train,[1,3]);            sigmax = ones(1,size(x_Train,2));
        muL = mean(L_Train,[1,3]);            sigmaL = ones(1,size(L_Train,2));
    case 'zscore'
        mux = mean(x_Train,[1,3]);            sigmax = std(x_Train,0,[1,3]);
        muL = mean(L_Train,[1,3]);            sigmaL = std(L_Train,0,[1,3]);
    case 'rescale-symmetric'
        mux = (max(x_Train,[],[1,3]) + min(x_Train,[],[1,3]))/2;            sigmax = (max(x_Train,[],[1,3]) - min(x_Train,[],[1,3]))/2;
        muL = (max(L_Train,[],[1,3]) + min(L_Train,[],[1,3]))/2;            sigmaL = (max(L_Train,[],[1,3]) - min(L_Train,[],[1,3]))/2;
    case 'rescale-zero-one'        
        mux = min(x_Train,[],[1,3]);            sigmax = max(x_Train,[],[1,3]) - min(x_Train,[],[1,3]); 
        muL = min(L_Train,[],[1,3]);            sigmaL = max(L_Train,[],[1,3]) - min(L_Train,[],[1,3]); 
    case 'none'
        mux = zeros(1,size(x_Train,2)); sigmax = ones(1,size(x_Train,2));
        muL = zeros(1,size(L_Train,2)); sigmaL = ones(1,size(L_Train,2));
end
for n = 1:size(x_Train,3)
    x_Train(:,:,n) = (x_Train(:,:,n) - mux) ./ sigmax;
    L_Train(:,:,n) = (L_Train(:,:,n) - muL) ./ sigmaL;
end

NNnet.mux = mux;    NNnet.sigmax = sigmax;
NNnet.muL = muL;    NNnet.sigmaL = sigmaL;
