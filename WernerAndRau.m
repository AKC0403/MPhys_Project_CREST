function [Voc_rad_array_WR, deltaVoc_rad_WR, sigma_g_array_WR, Eg_array_WR] = WernerAndRau(E, m, p0, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q, validregionStart, validRegionEnd)

Voc_rad_array_WR = zeros(size(m,1),size(m,2)); %Creates array of size 250x64 (size of spatial map)
Eg_array_WR = zeros(size(m,1),size(m,2));
sigma_g_array_WR = zeros(size(m,1),size(m,2));
deltaVoc_rad_WR = zeros(size(m,1),size(m,2));

E_fit = E(:);

validRegion = E >= validregionStart & E <= validRegionEnd & isfinite(E);

E_fit = E_fit(validRegion);


model = @(p,E) p(3).*(0.5.*erfc((p(1)-E)./(sqrt(2).*p(2)))).*(E.^2).*exp(-(E-p(1))./(k_eV*T_K));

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

        Eg_best = p_best(1);
        sigma_g_best = p_best(2);

        Eg_array_WR(i,j) = Eg_best;
        sigma_g_array_WR(i,j) = sigma_g_best;

        A_WernerRau = 0.5*erfc((Eg_best-E)./(sqrt(2)*sigma_g_best));

        Voc_rad_array_WR(i,j) = VocRadCalc(A_WernerRau, E, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q);

        integrationAMFlux = IntegrateFlux(E_Phi_eV, Phi_AM1point5_eV, Eg_best);
        integrationBBFlux = IntegrateFlux(E, Phi_BB_CL, Eg_best);

        if integrationAMFlux <= 0 && integrationBBFlux <= 0
            deltaVoc_rad_WR(i,j) = NaN;
            continue
        end
        Voc_SQ_WR = solveVocEquation(integrationAMFlux,integrationBBFlux,T_K, (k_eV*q));

        deltaVoc_rad_WR(i,j) = Voc_SQ_WR-Voc_rad_array_WR(i,j);
    end
end
end