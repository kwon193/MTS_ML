% Normalization (mean=0, std=1)

switch Normal_opt
    case 'zerocenter'
        muL = mean(L_Train(:,1,:,:),[1,4]);            sigmaL = ones(1,1,size(L_Train,3));
    case 'zscore'
        muL = mean(L_Train(:,1,:,:),[1,4]);            sigmaL = std(L_Train(:,1,:,:),0,[1,4]);
    case 'rescale-symmetric'
        muL = (max(L_Train(:,1,:,:),[],[1,4]) + min(L_Train(:,1,:,:),[],[1,4]))/2;            sigmaL = (max(L_Train(:,1,:,:),[],[1,4]) - min(L_Train(:,1,:,:),[],[1,4]))/2;
    case 'rescale-zero-one'        
        muL = min(L_Train(:,1,:,:),[],[1,4]);            sigmaL = max(L_Train(:,1,:,:),[],[1,4]) - min(L_Train(:,1,:,:),[],[1,4]); 
    case 'none'
        muL = zeros(1,1,size(L_Train,3)); sigmaL = ones(1,1,size(L_Train,3));
end
for n = 1:size(x_Train,2)
    L_Train(:,1,:,n) = (L_Train(:,1,:,n) - muL) ./ sigmaL;
end

NNnet.muL = muL;    NNnet.sigmaL = sigmaL;
