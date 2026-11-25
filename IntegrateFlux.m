function [IntegratedFlux] = IntegrateFlux(E_eV, Flux_eV, bandGapEnergy_eV)

    E_eV = E_eV(:);
    Flux_eV = Flux_eV(:);

    [E_eV_Sorted4Integration, index] = sort(E_eV);
    Flux_Sorted4Integration = Flux_eV(index);

    integrationRange_CaTe_eV = E_eV_Sorted4Integration >= bandGapEnergy_eV;

    if nnz(integrationRange_CaTe_eV) < 2
        IntegratedFlux = 0;
    else
        IntegratedFlux = trapz(E_eV_Sorted4Integration(integrationRange_CaTe_eV), Flux_Sorted4Integration(integrationRange_CaTe_eV));
    end
end