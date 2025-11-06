function [frac_volheat, hit_source, scat_type_vol, isEnter] = Interact_volumesource(x0, y0, z0, x1, y1, z1, Source_volumetric)
% 判断粒子路径是否穿过热源盒子（AABB）
%
% 输入与输出同上版本

frac_volheat = 1;
hit_source = false;
scat_type_vol = 0;
isEnter = false;

p0 = [x0; y0; z0];
p1 = [x1; y1; z1];

% direction vector
d = p1 - p0;

% Avoid division by zero
d(d == 0) = 1e-20;

source_box_xmin = Source_volumetric(1,2);
source_box_xmax = Source_volumetric(1,3);
source_box_ymin = Source_volumetric(1,4);
source_box_ymax = Source_volumetric(1,5);
source_box_zmin = Source_volumetric(1,6);
source_box_zmax = Source_volumetric(1,7);
%disp([source_box_xmin,source_box_xmax,source_box_ymin,source_box_ymax,source_box_zmin,source_box_zmax]);

% Slab method: tmin/tmax for each axis
t1 = (source_box_xmin - x0) / d(1);
t2 = (source_box_xmax - x0) / d(1);
t3 = (source_box_ymin - y0) / d(2);
t4 = (source_box_ymax - y0) / d(2);
t5 = (source_box_zmin - z0) / d(3);
t6 = (source_box_zmax - z0) / d(3);

tmin = max([min(t1,t2), min(t3,t4), min(t5,t6)]);
tmax = min([max(t1,t2), max(t3,t4), max(t5,t6)]);


if tmax >= tmin && tmax >= 0.00001 && tmin <= 0.99999 &&  tmin >= 0.00001
    hit_source = true;
    isEnter = true;
    scat_type_vol = 2;
    %disp(tmin);
    %disp(tmax);
    frac_volheat =  tmin;  % 进入位置的比例
    %disp(frac_volheat);
end
end