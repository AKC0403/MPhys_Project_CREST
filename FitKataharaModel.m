function KataharaFit = FitKataharaModel(p, E, k_eV, T_K, Eg)
    
    gamma_parameter = p(1);
    theta = p(2);
    B = p(3);
    C = p(4);

    E = E(:);

    t_max = max(E-Eg) + 20.*gamma_parameter;
    t = linspace(0, t_max, 100);

    U = (E-Eg) - t;

    integrand = exp(-abs(U./gamma_parameter).^theta).*sqrt(t);

    G = trapz(t, integrand, 2) ./ (2.*gamma_parameter.*gamma(1+1/theta));

    A_katahara = 1 - exp(-B.*G);

    KataharaFit = C.*A_katahara.*(E.^2).*exp(-(E-Eg)./(k_eV*T_K));

end