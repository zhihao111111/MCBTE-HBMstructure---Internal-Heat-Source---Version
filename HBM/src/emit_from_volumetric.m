function [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_volumetric(speed,Heat_source)
psign = 1;
x0 = Heat_source(1,2)+(Heat_source(1,3)-Heat_source(1,2))*rand();
y0 = Heat_source(1,4)+(Heat_source(1,5)-Heat_source(1,4))*rand();
z0 = Heat_source(1,6)+(Heat_source(1,7)-Heat_source(1,6))*rand();
%disp('[x0,y0,z0]');
%disp([x0,y0,z0]);

theta = acos(2*rand()-1);
phi = 2*pi*rand();

Vx = speed*sin(theta)*cos(phi);
Vy = speed*sin(theta)*sin(phi);
Vz = speed*cos(theta);

end

