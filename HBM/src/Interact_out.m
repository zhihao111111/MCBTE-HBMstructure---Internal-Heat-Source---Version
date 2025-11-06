function [xout,yout,zout,frac_in,hit_bnd_out,scat_type_out] = Interact_out(x0,y0,z0,x1,y1,z1,Out_bnd_data,plane_type,Normals)

%{
    This method checks if particle in its trajectory goes out of the domain. If it does, the curtailed trajectory's end point, the fraction of trajectory inside the domain are reported.
    It also reads boundary information and assign the type of boundary scattering the particle will go through and the boundary it will scatter from.
    该方法检查粒子在其轨迹上是否偏离了定义域。如果是，则报告被截断的轨迹的终点，轨迹在定义域内的分数。
    它还读取边界信息，并指定粒子将通过的边界散射类型和它将从的边界散射。
%}
X_high = Out_bnd_data(1);
Y_high = Out_bnd_data(2);
Z_high = Out_bnd_data(3);

xout = x1; yout=y1; zout=z1; frac_in=1; hit_bnd_out=0; scat_type_out=0;
flight_time = zeros(length(plane_type),2);
flight_time(:,1) = 1000;
flight_time(:,2) = (1:length(plane_type))';

%{
disp('flight_time');
disp(flight_time);
flight_time
        1000           1
        1000           2
        1000           3
        1000           4
        1000           5
        1000           6
%}

% The order of planes is y=0;x=W;y=W;x=0;z=0;z=thick;
if(y1~=y0)
    flight_time(1,1) = (0-y0)/(y1-y0);
    flight_time(3,1) = (Y_high-y0)/(y1-y0);
end
if(x1~=x0)
    flight_time(4,1) = (0-x0)/(x1-x0);
    flight_time(2,1) = (X_high-x0)/(x1-x0);
end

if(z1~=z0)
    flight_time(5,1) = (0-z0)/(z1-z0);
    flight_time(6,1) = (Z_high-z0)/(z1-z0);
end


Flight_vec = [x1-x0,y1-y0,z1-z0]'; % default vector is column vector
% Repeating trajectory vector to calculate dot product with each normal
Flight_mat = repmat(Flight_vec,[1,length(plane_type)]);

% it can only interact with planes with which it has negative dot product.
flight_time = flight_time(dot(Flight_mat,Normals')<0,:);


flight_time = flight_time(flight_time(:,1)>0,:);
flight_time = flight_time(flight_time(:,1)<1,:);
if(~isempty(flight_time))
    [frac_in,index]=min(flight_time(:,1));
    %disp('out');
    %disp([frac_in,index]);
    hit_bnd_out = flight_time(index,2);
    scat_type_out = plane_type(hit_bnd_out,1) + 1;
    xout = x0 + frac_in*(x1-x0);
    yout = y0 + frac_in*(y1-y0);
    zout = z0 + frac_in*(z1-z0);

%hit_bnd_out是碰撞的外边界的ID
%disp({'hit_bnd_out';hit_bnd_out});
%disp({'x,y,z';xout;yout;zout});

end