function [Voc_rad] = VocRadCalc(A, E_ev, Phi_AM1point5_eV, Phi_BB_eV, E_Phi_eV, k_eV, T_K, q)

    Phi_AM1point5_eV_interpolated = interp1(E_Phi_eV, Phi_AM1point5_eV, E_ev);

    upperIntegrand = Phi_AM1point5_eV_interpolated .* A;
    lowerIntegrand = Phi_BB_eV .* A;

    AMintegral = trapz(E_ev, upperIntegrand);
    BBintegral = trapz(E_ev, lowerIntegrand);
    ratio = (q*AMintegral)/(q*BBintegral);

    if ratio+1>0
        Voc_rad = (k_eV*T_K)*(log(ratio+1));
    else
        Voc_rad = NaN;
    end
end