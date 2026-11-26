function [Voc_rad_array_K, deltaVoc_rad_K, sigma_s_array_K, E_opt_array_K] = Kaiser(E, m, p0, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q, validStart, validEnd)

Voc_rad_array_K = zeros(size(m,1),size(m,2)); %Creates array of size 250x64 (size of spatial map)
E_opt_array_K = zeros(size(m,1),size(m,2));
sigma_s_array_K = zeros(size(m,1),size(m,2));
deltaVoc_rad_K = zeros(size(m,1),size(m,2));

E_fit = E(:);

validRegion = E >= validStart & E <= validEnd & isfinite(E);

E_fit = E_fit(validRegion);


model = @(p,E) p(3).*(0.5.*((exp((E-p(1)+(((p(2)).^2)./(2.*k_eV.*T_K)))./(k_eV.*T_K))).*(1-erf((E-p(1)+(((p(2)).^2)./(k_eV.*T_K)))./(p(2).*sqrt(2))))+(erf((E-p(1))./(p(2).*sqrt(2))))+1)).*(E.^2).*exp(-(E-p(1))./(k_eV*T_K));


options = optimset('Display','off','MaxFunEvals',3000,'MaxIter',3000);

%% 4 minute loop

for i = 1:size(m,1) %Move across all vertical points
    for j = 1:size(m,2) %Moves across all lateral points

        CL_intensity = double(squeeze(m(i,j,:)));
        CL_intensity = CL_intensity(:);

        CL_fit = CL_intensity(validRegion);

        %fit Werner and Rau
        error_function = @(p) sum((model(p,E_fit)-CL_fit).^2);
        p_best = fminsearch(error_function,p0,options);

        E_opt_best = p_best(1);
        sigma_s_best = p_best(2);

        E_opt_array_K(i,j) = E_opt_best;
        sigma_s_array_K(i,j) = sigma_s_best;

        A_Kaiser = 0.5.*((exp((E-E_opt_best+(((sigma_s_best).^2)./(2.*k_eV.*T_K)))./(k_eV.*T_K))).*(1-erf((E-E_opt_best+(((sigma_s_best).^2)./(k_eV.*T_K)))./(sigma_s_best.*sqrt(2))))+(erf((E-E_opt_best)./(sigma_s_best.*sqrt(2))))+1);

        Voc_rad_array_K(i,j) = VocRadCalc(A_Kaiser, E, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q);

        integrationAMFlux = IntegrateFlux(E_Phi_eV, Phi_AM1point5_eV, E_opt_best);
        integrationBBFlux = IntegrateFlux(E, Phi_BB_CL, E_opt_best);

        if integrationAMFlux <= 0 && integrationBBFlux <= 0
            deltaVoc_rad_K(i,j) = NaN;
            continue
        end
        Voc_SQ_WR = solveVocEquation(integrationAMFlux,integrationBBFlux,T_K, (k_eV*q));

        deltaVoc_rad_K(i,j) = Voc_SQ_WR-Voc_rad_array_K(i,j);
    end
end
end