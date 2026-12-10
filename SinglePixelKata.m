function SinglePixelKata(Eg,m,y,x,E,p0,validStart,validEnd,k_eV,T_K)

    CLintensity = double(squeeze(m(y,x,:)));

    E_fit = E(:);
    CL_fit = CLintensity(:);

    validRegion = E_fit >= validStart & E_fit <= validEnd & isfinite(E_fit) & isfinite(CL_fit);

    E_fit = E_fit(validRegion);
    CL_fit = CL_fit(validRegion);

    %p(1) = Eg_eV
    %p(2) = gamma
    %p(3) = theta
    %p(4) = alpha0
    %p(5) = d
    %p(6) = C

    model = @(p,E) FitKataharaModel(p, E, k_eV, T_K, Eg);

    error_function = @(p) sum((model(p,E_fit)-CL_fit).^2) + 1e12*(p(2)<1 || p(2)>2.5);

    options = optimset('Display','off','MaxFunEvals',3000,'MaxIter',3000);

    p_best = fminsearch(error_function,p0,options);

    figure

    plot(E_fit,CL_fit,'b')
    hold on

    plot(E_fit,model(p_best,E_fit),'r','LineWidth',2)

    xlabel('Energy (eV)')
    ylabel('CL intensity (a.u.)')
    legend('Experimental CL','Katahara fit')
    title('Katahara model fitting')
    grid on
    hold off
end