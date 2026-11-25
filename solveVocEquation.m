function [Voc_SQ] = solveVocEquation(integration_AM, integration_BB, Temperature_K, BoltzmannConstant_JperK)
    ratio = integration_AM/integration_BB;
    kToverQ = (BoltzmannConstant_JperK*Temperature_K)/1.6e-19;

    Voc_SQ = (kToverQ)*(log(ratio+1));
end