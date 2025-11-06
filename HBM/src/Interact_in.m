function [frac_in, hit_bnd_in, scat_type_in, isReject] = Interact_in(x0, y0, x1, y1, In_bnd_data, Prop_plane_in)

isReject = false;
X_low = In_bnd_data(:, 1);
X_high = In_bnd_data(:, 2);
Y_low = In_bnd_data(:, 3);
Y_high = In_bnd_data(:, 4);

flight_time = zeros(length(Prop_plane_in), 2);
flight_time(:, 1) = 1000;
flight_time(:, 2) = (1:length(Prop_plane_in))';

%disp('length(Prop_plane_in)');
%disp(length(Prop_plane_in));

for ii = 1:length(Prop_plane_in)
    % 判断线段一是否为垂直线段
    if abs(x1 - x0) < eps
        % 判断线段二是否为垂直线段
        if abs(X_high(ii) - X_low(ii)) < eps
            % 两条线段均为垂直线段，不存在交点
            continue;
        else
            % 计算线段二的斜率
            slope2 = (Y_high(ii) - Y_low(ii)) / (X_high(ii) - X_low(ii));
            intersection_x = x0; % 交点的 x 坐标与线段一相同
            intersection_y = slope2 * (intersection_x-X_low(ii)) + Y_low(ii); % 计算交点的 y 坐标
        end
    else
        % 判断线段二是否为垂直线段
        if abs(X_high(ii) - X_low(ii)) < eps
            % 计算线段一的斜率
            slope1 = (y1 - y0) / (x1 - x0);
            intersection_x = X_low(ii); % 交点的 x 坐标与线段二相同
            intersection_y = slope1 * (intersection_x-x0) + y0; % 计算交点的 y 坐标
        else
            % 计算线段一的斜率
            slope1 = (y1 - y0) / (x1 - x0);
            slope2 = (Y_high(ii) - Y_low(ii)) / (X_high(ii) - X_low(ii));

            if abs(slope1 - slope2) < eps % 平行或共线，不存在交点
                continue;
            else
            intercept1 = y0 - slope1 * x0;
            intercept2 = Y_low(ii) - slope2 * X_low(ii);

            intersection_x = (intercept2 - intercept1) / (slope1 - slope2);
            intersection_y = slope1 * intersection_x + intercept1;
            end
        end
    end



    % 判断交点是否在两条线段之间
    if (intersection_x < min(x0, x1) || intersection_x > max(x0, x1)) || (intersection_x < min(X_low(ii), X_high(ii)) || intersection_x > max(X_low(ii), X_high(ii)) )|| (min(y0, y1)-intersection_y > eps || intersection_y-max(y0, y1) > eps) || (min(Y_low(ii), Y_high(ii))-intersection_y > eps || intersection_y-max(Y_low(ii), Y_high(ii)) > eps )
        % 交点不在两条线段之间
        continue;
    end

        %disp('jiao');
%disp(intersection_x);
%disp(intersection_y);
%{
disp('x');
disp(x0);
disp(x1);
disp(y0);
disp(y1);
disp('jiao');
disp(intersection_x);
disp(intersection_y);
%}

    flight_time(ii, 1) = norm([intersection_x - x0, intersection_y - y0]) / norm([x1 - x0, y1 - y0]);
end

 %disp('flight_time');
 %disp(flight_time);

flight_time = flight_time(flight_time(:, 1) > 0.0001, :);
flight_time = flight_time(flight_time(:, 1) < 0.9999, :);
%disp(flight_time);

if ~isempty(flight_time)
    [frac_in, index] = min(flight_time(:, 1));
    %disp('[frac_in, index]');
    %disp([frac_in, index]);
    hit_bnd_in = flight_time(index, 2);
    %disp('hit_bnd_in');
    %disp(hit_bnd_in);

    y=y0+frac_in*(y1-y0);
    %disp('y');
    %disp(y);

    scat_type_in = Prop_plane_in(hit_bnd_in) + 1;
    isReject = true;
else
    isReject = false;
    frac_in = 1;
    hit_bnd_in = [];
    scat_type_in = [];
end
