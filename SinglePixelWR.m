function SinglePixelWR(m,y,x,p0,E,validStart,validEnd,k_eV,T_K)

    CLintensity = double(squeeze(m(y,x,:)));

    E_fit = E(:);
    CL_fit = CLintensity(:);

    validRegion = E_fit >= validStart & E_fit <= validEnd & isfinite(E_fit) & isfinite(CL_fit);

    E_fit = E_fit(validRegion);
    CL_fit = CL_fit(validRegion);

    %p(1) = Eg
    %p(2) = sigma_g
    %p(3) = C

    model = @(p,E) p(3).*(0.5.*erfc((p(1)-E)./(sqrt(2).*p(2)))).*(E.^2).*exp(-(E-p(1))./(k_eV*T_K));

    %initial guesses

    error_function = @(p) sum((model(p,E_fit)-CL_fit).^2); %+ 1e12*(p(1)<1.35 || p(1)>1.60 || p(2)<0.001 || p(2)>0.15 || p(3)<=0);

    p_best = fminsearch(error_function,p0);

    figure
    plot(E_fit,CL_fit,'b')
    hold on
    plot(E_fit,model(p_best,E_fit),'r','LineWidth',2)
    xlabel('Energy (eV)')
    ylabel('CL intensity (a.u.)')
    legend('Experimental CL','Fitted model')
    title('Rau & Werner model fitting')
    grid on
    hold off
end
