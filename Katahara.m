function [Voc_rad_array_Kata, deltaVoc_rad_Kata, gamma_array_Kata, theta_array_Kata] = Katahara(E, m, p0, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q, Eg_eV, validStart, validEnd)

Voc_rad_array_Kata = zeros(size(m,1),size(m,2)); %Creates array of size 250x64 (size of spatial map)
gamma_array_Kata = zeros(size(m,1),size(m,2));
theta_array_Kata = zeros(size(m,1),size(m,2));
deltaVoc_rad_Kata = zeros(size(m,1),size(m,2));

E_fit = E(:);

validRegion = E >= validStart & E <= validEnd & isfinite(E);

E_fit = E_fit(validRegion);

model = @(p,E) FitKataharaModel(p, E, k_eV, T_K, Eg_eV);

options = optimset('Display','off','MaxFunEvals',3000,'MaxIter',3000);

%% 4 minute loop

for i = 1:size(m,1) %Move across all vertical points
    for j = 1:size(m,2) %Moves across all lateral points

%for i = 190:199
    %for j = 24:33

        CL_intensity = double(squeeze(m(i,j,:)));
        CL_intensity = CL_intensity(:);

        CL_fit = CL_intensity(validRegion);

        %fit Katahara
        error_function = @(p) sum((model(p,E_fit)-CL_fit).^2) + 1e12*(p(2)<1 || p(2)>2.5);
        p_best = fminsearch(error_function,p0,options);

        gamma_best = p_best(1);
        theta_best = p_best(2);
        B_best = p_best(3);

        gamma_array_Kata(i,j) = gamma_best;
        theta_array_Kata(i,j) = theta_best;

        t_max = max(E-Eg_eV) + 20.*gamma_best;
        t = linspace(0, t_max, 100);

        U = (E-Eg_eV) - t;

        integrand = exp(-abs(U./gamma_best).^theta_best).*sqrt(t);

        G = trapz(t, integrand, 2) ./ (2.*gamma_best.*gamma(1+1/theta_best));

        A_Katahara = 1 - exp(-B_best.*G);

        Voc_rad_array_Kata(i,j) = VocRadCalc(A_Katahara, E, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q);

        integrationAMFlux = IntegrateFlux(E_Phi_eV, Phi_AM1point5_eV, Eg_eV);
        integrationBBFlux = IntegrateFlux(E, Phi_BB_CL, Eg_eV);

        if integrationAMFlux <= 0 && integrationBBFlux <= 0
            deltaVoc_rad_Kata(i,j) = NaN;
            continue
        end
        Voc_SQ_Kata = solveVocEquation(integrationAMFlux,integrationBBFlux,T_K, (k_eV*q));

        deltaVoc_rad_Kata(i,j) = Voc_SQ_Kata-Voc_rad_array_Kata(i,j);
    end
end
end