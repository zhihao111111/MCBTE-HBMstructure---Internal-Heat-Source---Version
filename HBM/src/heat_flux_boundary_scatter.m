function scat_type_modify = heat_flux_boundary_scatter(scat_type,heat_flux_index,Source_heatflux,x1,y1,z1,tolerance_error)

    xmin = Source_heatflux(heat_flux_index,3) - tolerance_error;
    xmax = Source_heatflux(heat_flux_index,4) + tolerance_error;
    ymin = Source_heatflux(heat_flux_index,5) - tolerance_error;
    ymax = Source_heatflux(heat_flux_index,6) + tolerance_error;
    zmin = Source_heatflux(heat_flux_index,7) - tolerance_error;
    zmax = Source_heatflux(heat_flux_index,8) + tolerance_error;
    
    in_heat_flux_region = (x1 >= xmin && x1 <= xmax && y1 >= ymin && y1 <= ymax && z1 >= zmin && z1 <= zmax);
    if in_heat_flux_region
        scat_type_modify = 2;
        %disp('particle in heat flux region');
    else
        scat_type_modify = scat_type;
        %disp('particle in reflect region');
    end
    
end

