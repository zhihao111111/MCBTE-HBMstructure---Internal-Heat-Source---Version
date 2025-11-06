function scat_type_modify = multi_heat_flux_boundary_scatter(scat_typeo,Source_heatflux,x1o,y1o,z1o,tolerance_error,hit_bnd_out)
    
    [num_source_heatflux,~] = size(Source_heatflux);
    in_heat_flux_region = 0;
    %disp(num_source_heatflux);
    
    for ii=1:num_source_heatflux
        if Source_heatflux(ii,1)==hit_bnd_out
            xmin = Source_heatflux(ii,3) - tolerance_error;
            xmax = Source_heatflux(ii,4) + tolerance_error;
            ymin = Source_heatflux(ii,5) - tolerance_error;
            ymax = Source_heatflux(ii,6) + tolerance_error;
            zmin = Source_heatflux(ii,7) - tolerance_error;
            zmax = Source_heatflux(ii,8) + tolerance_error;
            if (x1o >= xmin && x1o <= xmax && y1o >= ymin && y1o <= ymax && z1o >= zmin && z1o <= zmax)
                in_heat_flux_region = 1;
            end
        end
    end
    
    if in_heat_flux_region == 1
        scat_type_modify = 2;
        %disp('particle in heat flux region');
    else
        scat_type_modify = scat_typeo;
        %disp('particle in reflect region');
    end
    
end

