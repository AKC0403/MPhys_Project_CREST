function [Phi_BB] = PhiBBgenerator(E, q, h, c, k_eV, T_K)
    Phi_BB = (q^3)*((2*pi*E.^2)/((h^3)*(c^2))).*(1./(exp(E./(k_eV*T_K))-1));
end