res = thermConductCal();

function thermal_conductivity = thermConductCal()
  Qy = mean(sum(load('Qy300.txt'),2));
  thermal_conductivity = abs(Qy/5e7);
end