function [Voc_rad_array] = VocRadidealCalc(backgroundFitRegion, integrationRegion, E, m, Phi_AM1point5_eV, E_Phi_eV, k_eV, T_K, q, h, c, plateau_start, plateau_end)

Voc_rad_array = zeros(size(m,1),size(m,2)); %Creates array of size 250x64 (size of spatial map)

    for i = 1:size(m,1) %Move across all vertical points
        for j = 1:size(m,2) %Moves across all lateral points

            CL_intensity = double(squeeze(m(i,j,:)));

            baselineFit = polyfit(E(backgroundFitRegion), CL_intensity(backgroundFitRegion), 1); %Fit first degree polynomial 
            background = polyval(baselineFit, E); 

            CL_corrected = CL_intensity - background;

            E_limited = E(integrationRegion);
            CL_limited = CL_corrected(integrationRegion);

            A = (CL_limited.*exp(E_limited./(k_eV*T_K)))./E_limited.^2;
%{
            plateau_mask = (E_limited >= 1.46) & (E_limited <= 1.50); %potentially delete
            A_plateau = mean(log(A(plateau_mask))); %potentially delete

            A_CL_norm = A .^ (1/A_plateau); %potentially delete
%}
            plateau_mask = (E_limited >= plateau_start) & (E_limited <= plateau_end); %potentially delete
            A_plateau = mean(A(plateau_mask)); %potentially delete

            A_CL_norm = A ./ A_plateau; %potentially delete

            Phi_BB_CL = PhiBBgenerator(E_limited, q, h, c, k_eV, T_K);

            Voc_rad_array(i,j) = VocRadCalc(A_CL_norm, E_limited, Phi_AM1point5_eV, Phi_BB_CL, E_Phi_eV, k_eV, T_K, q);
        end
    end
end