switch TI_opt
    case 'TR'
        Newmark_gammaA = 0.5; Newmark_betaA = 0.25; Newmark_gammaB = 0.5; Newmark_betaB = 0.25;
        alphamA = 0; alphafA = 0; gammaA=Newmark_gammaA; betaA = Newmark_betaA;
        ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = betaA; ParaA.lambda4 = 1; ParaA.lambda5 = gammaA;
        ParaA.W1 = 1-alphafA; ParaA.W1L1 = 1-alphafA; ParaA.W2L2 = 0.5*(1-alphafA); ParaA.W3L3 = betaA*(1-alphafA); ParaA.W1L4 = 1-alphafA; ParaA.W2L5 = gammaA*(1-alphafA); ParaA.W1L6 = 1-alphamA;
        TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
    case 'U0V0'
        rhominA = 0; rhomaxA = 1; rhosA = 0;
        ParaA.lambda1 = 1; ParaA.lambda2 = 0.5; ParaA.lambda3 = 1/(1+rhominA)/(1+rhomaxA);
        ParaA.lambda4 = 1; ParaA.lambda5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA);
        ParaA.W1 = 1/(1+rhosA); ParaA.W1L1 = 1/(1+rhosA); ParaA.W2L2 = 1/2/(1+rhosA); ParaA.W3L3 = 1/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        ParaA.W1L4 = 1/(1+rhosA); ParaA.W2L5 = (3+rhominA+rhomaxA-rhominA*rhomaxA)/2/(1+rhominA)/(1+rhomaxA)/(1+rhosA); ParaA.W1L6 = (2+rhominA+rhomaxA+rhosA-rhominA*rhomaxA*rhosA)/(1+rhominA)/(1+rhomaxA)/(1+rhosA);
        TI_typeA = 'GS4_scheme'; ParaA.p = 1;        ParaA.alphaf = ParaA.W1;        ParaA.g = 1;
end