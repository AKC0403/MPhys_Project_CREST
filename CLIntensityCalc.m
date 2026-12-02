function [CL_Intensity_array] = CLIntensityCalc(E, m)

CL_Intensity_array = zeros(size(m,1),size(m,2)); %Creates array of size 250x64 (size of spatial map)

    for i = 1:size(m,1) %Move across all vertical points
        for j = 1:size(m,2) %Moves across all lateral points

            CL_intensity = double(squeeze(m(i,j,:)));

            CL_Intensity_array(i,j) = trapz(E, CL_intensity);
        end
    end
end