function [time]=BTE_solution_3D(~)
    %{
      This method solves the Boltzmann Transport Equation (BTE) for phonons in three-dimensional (3D) geometries.
      For running the simulation using distributed computing a dummy input (neglected) and a dummy output (simulation time, again not used) are assigned.
      Material properties, geometric description, and simulation parameters are supplied using designated text files.
      By supplying Measure_times.txt, a transient simulation is performed otherwise a steady-state simulation is performed.
      Output files contain three components of heat flux and deviation of temperature from equilibrium/linearization value.
    %}
%% Reading all the input files to pass it to all the workers
% Defining file names
File_mat = 'mat_data_my.txt'; % contains material data
File_param = 'Sim_param.txt'; % Other simulation paramters
File_out_bnd = 'Out_bnd.txt'; % The outer extents of the domain 
File_in_bnd = 'In_bnd.txt'; % Definition of any internal boundaries
File_bnd_prop = 'Boundary_prop.txt'; % Properties of all the boundaries
File_measure_reg = 'Measure_regions.txt'; % Regions where output is calculated
File_measure_time = 'Measure_times.txt'; % Measurement times for transient simulation
File_source_thermal_grad = 'Source_thermal_gradient.txt'; % Thermal gradient source
File_source_volumetric = 'Source_volumetric.txt';
File_source_heatflux = 'Source_heatflux.txt';
File_source_boundary = 'Source_boundary.txt';
File_define_mesh = 'define_mesh.txt';

%% ------------------------------输入文件-----------------------------
% Reading all the files at the head processor and distributing it to all the workers
if labindex==1
    %Reading file if they exist
    Mat_data = load(File_mat);
    Param = load(File_param);
    Out_bnd = load(File_out_bnd);
    In_bnd = load(File_in_bnd);
    Bnd_prop = load(File_bnd_prop);
    Measure_reg = load(File_measure_reg);
    Measure_time = load(File_measure_time);
    Source_thermal_grad = load(File_source_thermal_grad);
    Source_volumetric = load(File_source_volumetric);
    Source_heatflux = load(File_source_heatflux);
    Source_boundary = load(File_source_boundary);
    define_mesh = load(File_define_mesh);

    data_coll = {Mat_data;Param;Out_bnd;In_bnd;Bnd_prop;Measure_reg;
    Measure_time;Source_thermal_grad;Source_volumetric;Source_heatflux;Source_boundary;define_mesh}; %创建了一个原胞数组
    data_sent = labBroadcast(1,data_coll);
else
    data_sent = labBroadcast(1);
end % if labindex==1
   
% unzipping the cell array
Mat_data = data_sent{1};
Param = data_sent{2};
Out_bnd = data_sent{3};
In_bnd = data_sent{4};
Bnd_prop = data_sent{5};
Measure_reg = data_sent{6};
Measure_time = data_sent{7};
Source_thermal_grad = data_sent{8};
Source_volumetric = data_sent{9};
Source_heatflux = data_sent{10};
Source_boundary = data_sent{11};
define_mesh = data_sent{12};

tolerance_error = 1e-15;

% Defining debug files, can be commented out
DebugFile = fopen(['Monte_carlo' num2str(labindex) '.out'],'w');
fprintf(DebugFile, ['Hello! I am ' num2str(labindex) ' of ' num2str(numlabs) '\n']);

labBarrier;

if(isempty(Param))
    fprintf(DebugFile, 'Error in Simulation paramter file Sim_param.txt.\n');
    return;
else
    N = Param(1); %计算粒子数
    max_scat = Param(2); %散射发生的最大次数
    Vol_dom = Param(3); %模拟区域的体积
    Teq = Param(4); %平衡温度
end % if(isempty(Param) || strcmp(Param,File_param))

% Reading measurement times if exist and deciding on 'Steady state' vs 'Transient' simulation
if(isempty(Measure_time))
    Type = 'Steady'; %如果测量时间定义的文件为空，那么是稳态问题
else
    Type = 'Transient';
    time_points = Measure_time;
    [noTime,~] = size(time_points);
end % if(isempty(Measure_time))

% Reading reagions where output is requested
if(isempty(Measure_reg))
    fprintf(DebugFile, 'No measurement regions are specified.\n');
    return;
else
    Region_data = Measure_reg; %读取测量定义文件
end % if(isempty(Measure_reg) || strcmp(Measure_reg,

%% -------------------------定义几何区域----------------------------

if(isempty(Out_bnd) || strcmp(Out_bnd,File_out_bnd))
    fprintf(DebugFile, 'Outer boundaries are not specified. Please check the input.\n');
    return;
end % if(isempty(Out_bnd) || strcmp(Out_bnd,File_out_bnd))

% The outer boundaries are fixed in terms of their orientation. Assigning their normals.
Normals =  [0,1,0;
            -1,0,0;
            0,-1,0;
            1,0,0;
            0,0,1;
            0,0,-1];
        
% Reading internal boundaries if they exist
if(isempty(In_bnd) || strcmp(In_bnd,File_in_bnd))
    fprintf(DebugFile, 'Inner boundaries are not specified. Homogeneous domain\n');
else
    Normals = [Normals; In_bnd(:,5:7)]; % adding to normals %读取内边界文件的第5到第7列，即内边界的方向向量
    In_bnd = In_bnd(:,1:4); % keeping only x and y coordinates
end % if(isempty(In_bnd) || strcmp(In_bnd,File_in_bnd))

% Reading boundary properties
if(isempty(Bnd_prop) || strcmp(Bnd_prop,File_bnd_prop))
    fprintf(DebugFile, 'Boundary properties are not specified.\n');
    return;
else
    Prop_plane = Bnd_prop(:,2:5); %读取边界条件定义文件的第2到第5列
end % (isempty(Bnd_prop) || strcmp(Bnd_prop,File_bnd_prop))

[num_bnd,~] = size(Prop_plane);

%Y=0, X=max, Y=max, X=0, Z=0, Z=max
% finding area of all the outer boundaries
Area = [Out_bnd(1)*Out_bnd(3);
        Out_bnd(2)*Out_bnd(3);
        Out_bnd(1)*Out_bnd(3);
        Out_bnd(2)*Out_bnd(3);
        Out_bnd(1)*Out_bnd(2);
        Out_bnd(1)*Out_bnd(2)]; %几何体6个面的面积

%% -----------------------材料读取和性质计算-------------------------
if labindex ==1
    if(isempty(Mat_data) || strcmp(Mat_data, File_mat))
        fprintf(DebugFile,'No material data is provided. Please check the input \n');
    return;
    end

    [dataSi,Impurity]=Load_Mat_data(Teq,Mat_data); % Loads material properties
                                    % after making suitable
                                    % adjustments for the
                                    % current temperature.
    dataSi_get = labBroadcast(1,dataSi); % Sending data to all the workers
else
    dataSi_get = labBroadcast(1); % recieving data on all the workers
end % if labindex ==1

if labindex==1
    Impurity_get = labBroadcast(1,Impurity);
else
    Impurity_get = labBroadcast(1);
end

dataSi = dataSi_get;
Impurity = Impurity_get;
labBarrier; % making sure that all workers get the data before proceeding

F = dataSi(:,1); % Frequencies radians/sec %取数据文件的第一列，频率
V = dataSi(:,2); % velocities %取数据文件的第二列，群速度
tau = dataSi(:,3); % Relaxation times，弛豫时间
C_data = dataSi(:,4); % Modal heat capacities，单位频率的比热
tau_inv = 1./tau; % relaxation rates 1/弛豫时间
tau_im = dataSi(:,5); % impurity scattering rates 杂质散射率
Nmodes = length(F); %箱子（bin）的数量，是文件的行数

% sanity check for the material data. Theoretical values of thermal conductivity
ktest = sum(C_data.*V.*V.*tau)/3; %陈刚书公式6.57
fprintf(DebugFile,'The material thermal conductivity is %f \n',ktest);

% ----------------------------计算累积分布---------------------------------
cumul_base = zeros(Nmodes,1); %创建1列全0数组，行数是声子模式数目
cumul_coll = zeros(Nmodes,1);
cumul_vel  = zeros(Nmodes,1);
cumul_base(1) = C_data(1); %比热容数组第1个元素
cumul_coll(1) = C_data(1)*tau_inv(1); %比热容*（1/弛豫时间）
cumul_vel(1) = C_data(1)*V(1); %比热容*群速度

for i=2:Nmodes
    cumul_base(i) = cumul_base(i-1)+C_data(i);
    cumul_coll(i) = cumul_coll(i-1)+C_data(i)*tau_inv(i);
    cumul_vel(i) = cumul_vel(i-1) + C_data(i)*V(i);
end
C = cumul_base(Nmodes); % Heat capacity at Teq 
%将初始材料文件mat_data.txt，所有行的比热容累加，得到平衡温度时的热容，MONTE CARLO书的第38页，全书第242页
%% ------------------------计算热源-----------------------------------
% -----------------------isothermal boundary source------------------------
isothermal_index = find(Prop_plane(:,1)==1); %这里寻找了边界条件定义文件中的边界定义类型，找出类型1（等温边界）对应的边界序号，Pres_index即为等温边界的序号
if isempty(isothermal_index)
    num_source_isothermal = 0;
    DevE_pres = 0;
else
    [num_source_isothermal,~] = size(isothermal_index);
    DevE_pres = zeros(num_source_isothermal,1);
     for ii=1:num_source_isothermal
         ID = isothermal_index(ii);
         if(strcmpi(Type,'Steady'))
             DevE_pres(ii) = Area(ID)*abs(Teq-Prop_plane(ID,2))*cumul_vel(Nmodes)/4; %（平衡温度-等温边界温度）的绝对值*比热容*群速度/4，MCBTE文献公式29
         else
             DevE_pres(ii) = time_points(end,1)*Area(ID)*abs(Teq-Prop_plane(ID,2))*cumul_vel(Nmodes)/4;
         end % if(strcmpi(Type,'Steady'))
     end % for ii=1:num_source_isothermal
end % isempty(isothermal_index)
disp('Teq');
disp(Teq);
disp('DevE_pres');
disp(DevE_pres);

% -----------------------thermal gradient source---------------------------
if isempty(Source_thermal_grad)
    num_source_thermal_grad = 0;
    DevE_body = 0;
else
    [num_source_thermal_grad,~] = size(Source_thermal_grad);
end % if(isempty(Thermal_grad))

if num_source_thermal_grad~=0
    DevE_body = zeros(num_source_thermal_grad,1);
    for ii=1:num_source_thermal_grad
        grad_x = Source_thermal_grad(ii,3); %x方向的温度梯度
        grad_y = Source_thermal_grad(ii,4); %y方向的温度梯度
        grad_z = Source_thermal_grad(ii,5);
        if(strcmpi(Type,'Steady'))
            DevE_body(ii) = sqrt(grad_x^2 + grad_y^2 + grad_z^2)*Vol_dom*cumul_vel(Nmodes)/2; %温度梯度的模*模拟区域体积*比热容*群速度/2，MCBTE文献公式29
        else
            DevE_body(ii) = time_points(end,1)*sqrt(grad_x^2 + grad_y^2 + grad_z^2)*Vol_dom*cumul_vel(Nmodes)/2;
        end % if(strcmpi(Type,'Steady'))
    end % for ii=1:num_source_thermal_grad
end % if num_source_thermal_grad~=0

% --------------------volumetric heat source-----------------------

if isempty(Source_volumetric)
    num_source_volumetric = 0;
    DevE_volumetric = 0;
else
    num_source_volumetric = Source_volumetric(end,1);
    if num_source_volumetric~=0
        DevE_volumetric = zeros(num_source_volumetric,1);
        for ii=1:num_source_volumetric
            volumetric_strength = Source_volumetric(ii,8);
            source_volumetric = (Source_volumetric(ii,3)-Source_volumetric(ii,2))*(Source_volumetric(ii,5)-Source_volumetric(ii,4))*(Source_volumetric(ii,7)-Source_volumetric(ii,6));
            %DevE_volumetric(ii) = volumetric_strength*time_points(end,1)*source_volumetric-cumul_base(Nmodes)*source_volumetric*Teq;
            DevE_volumetric(ii) = volumetric_strength*time_points(end,1)*source_volumetric;
            %disp({'volumetric_strength';volumetric_strength;'source_volumetric';source_volumetric});
            %disp({'DevE_volumetric(ii) first term';volumetric_strength*time_points(end,1)*source_volumetric});
            %disp({'DevE_volumetric(ii) second term';cumul_base(Nmodes)*source_volumetric*Teq});
        end % for ii=1:num_source_volumetric
    end % num_source_volumetric~=0
end
disp('volumetric_strength');
disp(volumetric_strength);
disp('DevE_volumetric');
disp(DevE_volumetric);
% ----------------------------heat flux source--------------------------
if isempty(Source_heatflux)
    num_source_heatflux=0;
    DevE_heatflux = 0;
else
    [num_source_heatflux,~] = size(Source_heatflux);
end

if num_source_heatflux~=0
    DevE_heatflux = zeros(num_source_heatflux,1);
    for ii=1:num_source_heatflux
        area_strength = Source_heatflux(ii,2);
        x_length = Source_heatflux(ii,4)-Source_heatflux(ii,3);
        y_length = Source_heatflux(ii,6)-Source_heatflux(ii,5);
        z_length = Source_heatflux(ii,8)-Source_heatflux(ii,7);
        if x_length <= tolerance_error
            x_length = 1;
        end
        if y_length <= tolerance_error
            y_length = 1;
        end
        if z_length <= tolerance_error
            z_length = 1;
        end
        source_area = x_length*y_length*z_length;
        %DevE_heatflux(ii) = area_strength*time_points(end,1)*source_area-time_points(end,1)*source_area*Teq*cumul_vel(Nmodes)/4; 
        DevE_heatflux(ii) = abs(area_strength)*time_points(end,1)*source_area;
        %disp({'area_strength';area_strength;'source_area';source_area});
        %disp({'DevE_heatflux(ii) first term';area_strength*time_points(end,1)*source_area});
        %disp({'DevE_heatflux(ii) second term';time_points(end,1)*source_area*Teq*cumul_vel(Nmodes)/4});
        %disp({'DevE_heatflux(ii)';ii;DevE_heatflux(ii)});
    end % for ii=1:num_source_heatflux
end % if num_source_heatflux~=0

% -----------------------temperature boundary source------------------------

if isempty(Source_boundary)
    num_source_boundary=0;
    DevE_boundary = 0;
else
    [num_source_boundary,~] = size(Source_boundary);
end

if num_source_boundary~=0
    DevE_boundary = zeros(num_source_boundary,1);
    for ii=1:num_source_boundary
        boundary_temperature = Source_boundary(ii,2);
        x_length = Source_boundary(ii,4)-Source_boundary(ii,3);
        y_length = Source_boundary(ii,6)-Source_boundary(ii,5);
        z_length = Source_boundary(ii,8)-Source_boundary(ii,7);
        if x_length <= tolerance_error
            x_length = 1;
        end
        if y_length <= tolerance_error
            y_length = 1;
        end
        if z_length <= tolerance_error
            z_length = 1;
        end
        source_area = x_length*y_length*z_length;
        if(strcmpi(Type,'Steady'))
             DevE_boundary(ii) = source_area*abs(Teq-boundary_temperature)*cumul_vel(Nmodes)/4; %（平衡温度-等温边界温度）的绝对值*比热容*群速度/4，MCBTE文献公式29
         else
             DevE_boundary(ii) = time_points(end,1)*source_area*abs(Teq-boundary_temperature)*cumul_vel(Nmodes)/4;
         end % if(strcmpi(Type,'Steady'))
    end % for ii=1:num_source_boundary
end % if num_source_boundary~=0


% -----------------------偏差能量归一化---------------------------------
num_dev = num_source_isothermal + num_source_thermal_grad + num_source_volumetric + num_source_heatflux + num_source_boundary; 
%可以理解为num_dev是发射粒子源的数目

if (num_dev<1) 
    % No sources found need to abort
    fprintf(DebugFile,'No sources are found!! exiting the simulation\n');
    return ;
else
    DevE = [];
    if num_source_isothermal~=0
        DevE = [DevE;DevE_pres];
    end
    if num_source_thermal_grad~=0
        DevE = [DevE;DevE_body];
    end
    if num_source_volumetric~=0
        DevE = [DevE;DevE_volumetric];
    end 
    if num_source_heatflux~=0
        DevE = [DevE;DevE_heatflux];
    end
    if num_source_boundary~=0
        DevE = [DevE;DevE_boundary];
    end
end % if (num_dev<1)

%disp({'num_source_isothermal';num_source_isothermal;'DevE_pres';DevE_pres});
%disp({'num_source_thermal_grad';num_source_thermal_grad;'DevE_body';DevE_body});
%disp({'num_source_volumetric';num_source_volumetric;'DevE_volumetric';DevE_volumetric});
%disp({'num_source_heatflux';num_source_heatflux;'DevE_heatflux';DevE_heatflux});

Cum_devE = cumsum(DevE);
Eeff = Cum_devE(end)/N; %MCBTE文献第3.1节，effective deviational energy的计算
disp('DevE');
disp(DevE);
disp('总偏差能');
disp(Cum_devE);
% normalizing Deviational energy
Cum_devE = Cum_devE./Cum_devE(end); %归一化有效偏离能（normalized cumulative
% deviational energy），MCBTE文献第3.1节

prob = 0;
total_scat=0;
imp_scat =0;

% File to report real time progress at each worker
prog_ID = fopen(['Progress' num2str(labindex) '.txt'],'w');
labBarrier;

%% --------------------定义测量区域------------------------------------
%Detector = Produce_detect(Region_data(:,1:6),Region_data(:,7)); %第一个元素是测量区域，第二个元素是网格细化程度
Detector = Produce_detect_simple_mesh(Region_data(:,1:6),define_mesh);
% stores centroids of the Detectors, useful in transient cases
Centroids = [(Detector(:,1)+Detector(:,2))/2, (Detector(:,3)+Detector(:,4))/2, (Detector(:,5)+Detector(:,6))/2 ]; %测量区域的中心

[noDetect, ~] = size(Detector); %noDetect是测量区域的数目，测量区域是长方形的，可以有多个
if(strcmpi(Type,'Steady'))
    T = zeros(noDetect,Nmodes); % Temperature solutions %行数是测量区域的数目，列数是箱子（bin）数
    Qx = zeros(noDetect,Nmodes); % Heat flux x component
    Qy = zeros(noDetect,Nmodes); % Heat flux y component
    Qz = zeros(noDetect,Nmodes); % Heat flux z component
elseif(strcmpi(Type,'Transient'))    
    T = zeros(noDetect,noTime); % Temperature solutions
    Qx = zeros(noDetect,noTime); % Heat flux x component
    Qy = zeros(noDetect,noTime); % Heat flux y component
    Qz = zeros(noDetect,noTime); % Heat flux z component
end % if(strcmpi(Type,

%% -------------------------主循环-粒子循环-------------------------
tic;%tic 启动秒表计时器来测量性能
for ii=labindex:numlabs:N % loop over N particles %从labindex开始到N结束，步长为numlabs,
    %numlabs相当于是matlab自带的变量，可以理解为并行的数目，所以这个循环以numlabs为步长是为了并行计算
    if(mod(ii*1000,N)==0)
        fprintf(prog_ID,'Current %f  \n',ii*100/N);
        disp(num2str(ii*100/N));
    end
    Scatt_count =0;
%% -------------------------主循环-粒子发射-------------------------
    % choosing source to emit particle from
    R = rand(); %取0到1之间的随机数
    for jj=1:num_dev %遍历所有粒子发射源（等温边界和热源），这里jj可以理解为粒子源的序号，是第几个粒子发射源
        if R<Cum_devE(jj) %Cum_devE是归一化有效偏离能
            break;
        end % if R<Cum_devE(jj)
    end % for jj=1:num_sources

    if (jj<=num_source_isothermal) % emit from prescribed bnd
        mode = select_mode(cumul_vel,Nmodes); 
        speed = V(mode); 
        [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_bnd(jj,isothermal_index,Prop_plane(isothermal_index,:),Out_bnd,Normals(isothermal_index,:),speed,Teq);
        
    elseif jj > num_source_isothermal && jj <= num_source_isothermal+num_source_thermal_grad % emit from body  source
        thermal_grad_index = jj-num_source_isothermal;
        mode = select_mode(cumul_vel,Nmodes); % calculating index of frequency
        speed = V(mode);
        [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_body(thermal_grad_index,Source_thermal_grad,Detector,speed);
        %Source_data包含温度梯度信息，Detector包含测量区域和网格细化程度
        %！！！值得注意的是，粒子发射的区域是Detector中的区域，也就是说在Measure_region.txt测量区域文件定义中，必须包含所有的温度梯度区域

    elseif jj > num_source_isothermal+num_source_thermal_grad && jj <= num_source_isothermal+num_source_thermal_grad+num_source_volumetric
        mode = select_mode(cumul_base,Nmodes);
        speed = V(mode);
        [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_volumetric(speed,Source_volumetric);
    
    elseif jj > num_source_isothermal+num_source_thermal_grad+num_source_volumetric && jj <= num_source_isothermal+num_source_thermal_grad+num_source_volumetric+num_source_heatflux
        mode = select_mode(cumul_vel,Nmodes); 
        speed = V(mode); 
        heat_flux_index = jj-(num_source_isothermal+num_source_thermal_grad+num_source_volumetric); %（多个热流边界时）具体是第几个热流边界发射粒子
        [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_heatflux(heat_flux_index,Source_heatflux,Normals,speed);
        %disp({'heat flux particle';Vx;Vy;Vz;x0;y0;z0});
    else
        mode = select_mode(cumul_vel,Nmodes); 
        speed = V(mode); 
        heat_boundary_index = jj-(num_source_isothermal+num_source_thermal_grad+num_source_volumetric+num_source_heatflux);
        [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_heatflux(heat_boundary_index,Source_boundary,Normals,speed);%可以使用和热流边界一样的发射函数
    end % if (jj<=num_pres) % emit from prescribed bnd

    finished = false; % current particle is active as long as this is false
    mode_change = true;
    imp_draw = true;

    if(strcmpi(Type,'Transient'))
        % selecting time for emission随机选择发射时间
        t0 = rand()*time_points(end);
        % Finding time coordinate for the start
        it=1;
        while (time_points(it)< t0)
            it = it + 1;
        end
    elseif(strcmpi(Type,'Steady'))
        t0 = 0; % Initialization always at zero pseudo-time
    end % if(strcmpi(Type,

    scat_type = 0;
    hit_bnd = 0;
 %% -------------------------主循环-粒子运动-------------------------
    while ~finished

%-------------------------计算粒子的首次位移-----------------------------
        if(strcmpi(Impurity,'yes')) % impurity scattering is included
            if(mode_change)
                Delt1 = -tau(mode)*log(1-rand()); %MCBTE文献3.3节公式45，这里弛豫时间tau是声子模式的函数
                Delt2 = -tau_im(mode)*log(1-rand()); % impurity scattering time杂质散射时间
            elseif(imp_draw)
                Delt2 = -tau_im(mode)*log(1-rand()); % impurity scattering time
            end % if(mode_change)
            total_scat = total_scat +1 ;
            if(Delt1<Delt2)
                Delt=Delt1;
                scat_type = 1;  % 1 for 3 phonon, 2 for isothermal, 3 for adiabatic 4 periodic 5 impurity
            else
                Delt = Delt2;
                scat_type = 5;
            end

        else % impurity scattering is not explicitly included set Delt2 very high

            if(mode_change)
                Delt1 = -tau(mode)*log(1-rand());
                Delt2 = 1; % impurity scattering time
            elseif(imp_draw)
                Delt2 = 1; % impurity scattering time
            end % if(mode_change)
            total_scat = total_scat +1 ;
            if(Delt1<Delt2)
                Delt=Delt1;
                scat_type = 1;  % 1 for 3 phonon, 2 for isothermal, 3 for adiabatic 4 periodic 5 impurity
            else
                Delt = Delt2;
                scat_type = 5;
            end
        end % if(strcmpi(Impurity,

        t1 = t0 + Delt;
        x1 = x0 + Vx*Delt;
        y1 = y0 + Vy*Delt;
        z1 = z0 + Vz*Delt;
        
%得到粒子首次位移的终点(x1,y1,z1)后，应判断粒子轨迹是否与外边界碰撞
%如果碰撞了，那么粒子位移的终点应该是碰撞点，而不是之前的终点     
%-----------------------检测粒子和外边界碰撞------------------------------

        in=true;
        if(x1>Out_bnd(1) || x1<0 || y1>Out_bnd(2) || y1<0 || z1>Out_bnd(3) || z1<0)
            in=false;
        end
        
        if(~in) % 粒子和外边界碰撞时，计算碰撞点xout,yout,zout

            [xout,yout,zout,frac_in,hit_bnd_out,scat_type_out] = Interact_out(x0,y0,z0,x1,y1,z1,Out_bnd,Prop_plane(1:6,1),Normals(1:6,:));
            %碰撞点坐标xout,yout,zout；粒子轨迹在计算区域内部的比例frac_in
                                
            x1o=xout;
            y1o=yout;
            z1o=zout;
            t1o = t0 + Delt*frac_in;
            hit_bndo = hit_bnd_out; % Outer boundaries are stored first in the sequence
            scat_typeo = scat_type_out;

            %------------------------热流边界的判断-------------------------
            %判断粒子是碰撞到边界的绝热部分还是热流部分
            %实现的情况是，所有热源都在同一个面上，其他情况代码不适用！！！
            if num_source_heatflux ~= 0
                % 找出 Source_heatflux 文件中第一列的不同值
                unique_source_heatflux_values = unique(Source_heatflux(:, 1));

                for i = 1:length(unique_source_heatflux_values)
                    current_value = unique_source_heatflux_values(i);
                    %disp(current_value);
                    %disp(hit_bnd_out);
                    %disp('ss');
                    %disp(Source_heatflux);
                    if hit_bnd_out == current_value
                        scat_type_modify = multi_heat_flux_boundary_scatter(scat_typeo,Source_heatflux,x1o,y1o,z1o,tolerance_error,hit_bnd_out);
                        scat_typeo = scat_type_modify;
                    end
                end
            end
            if num_source_boundary~=0
                unique_source_boundary_values = unique(Source_boundary(:, 1));
                for i = 1:length(unique_source_boundary_values)
                    current_value = unique_source_boundary_values(i);
                    if hit_bnd_out == current_value
                        scat_type_modify = multi_heat_flux_boundary_scatter(scat_typeo,Source_boundary,x1o,y1o,z1o,tolerance_error,hit_bnd_out);
                        scat_typeo = scat_type_modify;
                    end
                end
            end


        end % if(~in)

%-----------------------检测粒子和内边界碰撞------------------------------
        isReject = false;
        if(num_bnd>6) %检查与内部边界的相互作用目前只适用于单元格中的一个孔，该孔的壁与坐标平面对齐

            % finding the coordinates of the extents of
            % internal boundaries
            %Xpt = unique(In_bnd(:,1));
            %Ypt = unique(In_bnd(:,2));
            %Zpt = [0;Out_bnd(3)];

            %删 [isContr, len1] = findContr3D(x0,y0,z0,x1,y1,z1,Xpt,Ypt,Zpt);

            %删 if(isContr && len1~=0) % particle crosses internal boundary粒子穿过内部边界

            %disp('shurucanshu');
            %disp(x0);
            %disp(y0);
            %disp(x1);
            %disp(y1);
            %disp(In_bnd);
            %disp(Prop_plane);
                [frac_in, hit_bnd_in, scat_type_in,isReject] = Interact_in(x0,y0,x1,y1,In_bnd,Prop_plane(7:end,1));                      

                if(isReject)
                    xin = x0 + frac_in*(x1-x0);
                    yin = y0 + frac_in*(y1-y0);
                    zin = z0 + frac_in*(z1-z0);
                    x1i=xin;
                    y1i=yin;
                    z1i=zin;

                    %disp('x');
                    %disp(x1);
                    %disp(y1);
                    %{
        if(x1>61e-9 && y1<59e-9 && y1>41e-9)
            disp('yes');
            disp(x1);
            disp(y1);
        end
                    %}

                    hit_bndi = hit_bnd_in + 6; % 6 outer boundaies are stored first
                    scat_typei = scat_type_in;
                    t1i = t0 + frac_in*Delt; % t1-t0 ~=Delt here. it could have been updated by outer boundary
                end % if(~isReject)

            %end % if(isContr && len1~=0) 

        end % if(num_bnd>6)
        if(~in&&isReject)
            if(t1i>t1o)
                x1=x1o;
                y1=y1o;
                z1=z1o;
                hit_bnd=hit_bndo;
                scat_type=scat_typeo;
                t1=t1o;
            else
                x1=x1i;
                y1=y1i;
                z1=z1i;
                hit_bnd=hit_bndi;
                scat_type=scat_typei;
                t1=t1i;
            end
        elseif(~in&&~isReject)
            x1=x1o;
            y1=y1o;
            z1=z1o;
            hit_bnd=hit_bndo;
            scat_type=scat_typeo;
            t1=t1o;
        elseif(in&&isReject)
            x1=x1i;
            y1=y1i;
            z1=z1i;
            hit_bnd=hit_bndi;
            scat_type=scat_typei;
            t1=t1i;
        end
        %disp('x');
        %disp(x1);
        %disp(y1);
        %{
        if(x1>61e-9 && y1<59e-9 && y1>41e-9)
            disp('yes');
            disp(x0);
            disp(y0);            
            disp(x1);
            disp(y1);
        end
        %}


        
%% -----------------------计算粒子轨迹对温度和热流的贡献------------------------ 
        % Sampling step depends on whether it is a steady
        % state simulation or transient one采样步长取决于是稳态模拟还是瞬态模拟

        if (strcmpi(Type,'Steady'))
            %  It is a Steady-state simulation
            % 在大多数情况下，当我们进行稳态模拟时，我们也需要模型分解。很容易通过编辑下面的代码来关闭它

            for jj=1:noDetect

                Xpt=[Detector(jj,1);Detector(jj,2)];
                Ypt=[Detector(jj,3);Detector(jj,4)];
                Zpt=[Detector(jj,5);Detector(jj,6)];
                
                %disp('x0');
                %disp(x0);
                %disp(y0);
                %disp(z0);
                %disp('x1');
                %disp(x1);
                %disp(y1);
                %disp(z1);
                %disp('Xpt');
                %disp(Xpt);
                %disp(Ypt);
                %disp(Zpt);
              


                [isContr, len] = findContr3D(x0,y0,z0,x1,y1,z1,Xpt,Ypt,Zpt);
                %该方法计算粒子轨迹是否与当前空间单元相交，进而计算粒子轨迹在空间单元内的长度

                if isContr==1
                    Dx = abs(Detector(jj,1)-Detector(jj,2));
                    Dy = abs(Detector(jj,3)-Detector(jj,4));
                    Dz = abs(Detector(jj,5)-Detector(jj,6));

                    T(jj,mode) = T(jj,mode) + psign*Eeff*len/C/(Dx*Dy*Dz)/V(mode); % temperature，MCBTE文献公式59
                    %这里的Eeff是有效偏离能，
                    %len是粒子路径的长度（is total absolute length traveled by particle i），
                    %C是热容，Dx*Dy*Dz是体积，V(mode)是群速度
                    Qx(jj,mode) = Qx(jj,mode) + psign*Eeff*len*Vx/V(mode)/(Dx*Dy*Dz); % heat flux，MCBTE文献公式60
                    Qy(jj,mode) = Qy(jj,mode) + psign*Eeff*len*Vy/V(mode)/(Dx*Dy*Dz); % heat flux
                    Qz(jj,mode) = Qz(jj,mode) + psign*Eeff*len*Vz/V(mode)/(Dx*Dy*Dz); % heat flux
                end % if isContr==1

            end % for jj=1:noDetect

        elseif(strcmpi(Type,'Transient'))
            % It is Transient simulation

            while( it<(length(time_points)+1) && time_points(it)<=t1 )

                X_c = x0 + Vx*(time_points(it) - t0);
                Y_c = y0 + Vy*(time_points(it) - t0);
                Z_c = z0 + Vz*(time_points(it) - t0);

                % finding the cell to which the particle belong
                index_pos = dsearchn(Centroids,[X_c,Y_c,Z_c]);

                Dx = abs(Detector(index_pos,1)-Detector(index_pos,2));
                Dy = abs(Detector(index_pos,3)-Detector(index_pos,4));
                Dz = abs(Detector(index_pos,5)-Detector(index_pos,6));

                % Sampling the observables
                T(index_pos,it) = T(index_pos, it) + psign*Eeff/C/(Dx*Dy*Dz);
                Qx(index_pos,it) = Qx(index_pos,it) + psign*Eeff*Vx/(Dx*Dy*Dz);
                Qy(index_pos,it) = Qy(index_pos,it) + psign*Eeff*Vy/(Dx*Dy*Dz);
                Qz(index_pos,it) = Qz(index_pos,it) + psign*Eeff*Vz/(Dx*Dy*Dz);

                it = it +1;

            end % while(time_points(it)<=t1)

        end % (strcmpi(Type,'Steady'))

%% --------------------------实现散射对粒子的影响------------------------------- 

        switch scat_type %依据散射类型，1是3声子散射，2是等温边界，3是绝热边界，4是周期边界，5是杂质散射，6是界面

          case 1 % --------------Three phonon process----------------------

            % select post-collision mode
            mode = select_mode(cumul_coll,Nmodes); %选择声子模式，放入哪个箱子
            %值得注意的是，这里的cumul_coll(1) = C_data(1)*tau_inv(1);比热容*（1/弛豫时间），这是在之前计算的
            %这里对应MCBTE文献公式23下方的解释"Post scattering, new deviational
            %particles are drawn from the distribution"

            % Time to next 3 phonon scattering will change
            % Time to next impurity scattering will also change
            mode_change = true;
            imp_draw = false;

            % Sampling new random direction of travel
            %随机决定粒子的新方向
            Theta = 2*pi()*rand(); % azimuthal angle
            cos_phi = 2*rand()-1; % Polar angle

            Vx = V(mode)*cos_phi;
            Vy = V(mode)*sqrt(1-cos_phi^2)*cos(Theta);
            Vz = V(mode)*sqrt(1-cos_phi^2)*sin(Theta);
            x0=x1; %粒子移动到新的位置，这个位置在之前就已经算出了，但是没有使用
            y0=y1;
            z0=z1;
            t0=t1;
            Scatt_count = Scatt_count +1;

          case 2 % ----------------isothermal boundary---------------------
            finished = true;

          case 3 % -----------------interface is hit--------------
              
            mode_change = false;
            imp_draw = false;

            % Updating time available for next collision
            Delt1 = Delt1 - (t1-t0);
            Delt2 = Delt2 - (t1-t0);

            spec = Prop_plane(hit_bnd,2); % Specular and diffuse reflection
            trans = Prop_plane(hit_bnd,3); % Transmission and reflection
            nx = Normals(hit_bnd,1);
            ny = Normals(hit_bnd,2);
            nz = Normals(hit_bnd,3);

            Rtrans = rand();
            Rspec = rand();

            if (Rtrans<trans) % reflection
                if (Rspec<spec ) % specular reflection

                    V_new = reflection([Vx;Vy;Vz],[nx;ny;nz]);

                    Vx = V_new(1); Vy=V_new(2); Vz=V_new(3);
                else % diffusive reflection

                    % Finding random directions
                    Theta = 2*pi()*rand(); % azimuthal angle

                    U = rand(); % for sampling polar angle

                    cos_phi = sqrt(U);
                    sin_phi = sqrt(1-U);

                    % mode does not change
                    VX = V(mode)*cos_phi;
                    VY = V(mode)*sin_phi*cos(Theta);
                    VZ = V(mode)*sin_phi*sin(Theta);

                    % Orienting so that emitted properly.
                    Rot = Orient([1;0;0],[nx;ny;nz]);
                    V_new = Rot*[VX;VY;VZ];
                    Vx=V_new(1); Vy=V_new(2); Vz=V_new(3);

                end % if (rand()<spec )

            else % transmission
                if (Rspec>spec )    % diffusive transmission     % (specular transmission)
                
                    % Finding random directions
                    Theta = 2 * pi() * rand(); % azimuthal angle

                    U = rand(); % for sampling polar angle

                    cos_phi = sqrt(U);
                    sin_phi = sqrt(1 - U);

                    % mode does not change
                    VX = V(mode) * cos_phi;
                    VY = V(mode) * sin_phi * cos(Theta);
                    VZ = V(mode) * sin_phi * sin(Theta);

                    % Orienting so that emitted properly.
                    Rot = Orient([1; 0; 0], -[nx; ny; nz]); % 反向边界法向量
                    V_new = Rot * [VX; VY; VZ];
                    Vx = V_new(1); Vy = V_new(2); Vz = V_new(3);
                end % if (Rspec < spec )
                
            end
                

            x0=x1;
            y0=y1;
            z0=z1;
            t0=t1;

            % Scattering count is not increased as this
            % does not result in relaxation 

          case 4 % -------------------Periodic boundary-------------------

            % this implementation assumes that Teq is same
            % at both the boudaries in pair
            mode_change = false;
            imp_draw = false;
            % Updating time available for next collision
            Delt1 = Delt1 - (t1-t0);
            Delt2 = Delt2 - (t1-t0);

            % everything will be same only the translation vector will
            % be added to final position
            x0 = x1 + Prop_plane(hit_bnd,2);
            y0 = y1 + Prop_plane(hit_bnd,3);
            z0=z1 + Prop_plane(hit_bnd,4);
            t0 = t1;

            % Again this scattering does not result in relaxation

          case 5 % ----------------Impurity scattering---------------------

            % this only randomizes the travelling direction
            % without changing the mode
            mode_change = false;
            imp_draw = true;
            % Updating time available for next collision
            Delt1 = Delt1 - (t1-t0);
            % New impurity scattering time will be drawn

            Theta = 2*pi()*rand();
            cos_phi = 2*rand()-1;

            Vx = V(mode)*cos_phi;
            Vy = V(mode)*sqrt(1-cos_phi^2)*cos(Theta);
            Vz = V(mode)*sqrt(1-cos_phi^2)*sin(Theta);
            x0=x1;
            y0=y1;
            z0=z1;
            t0=t1;

            imp_scat = imp_scat +1;
            % this scattering also does not result in relaxation

          otherwise % added for debugging
            fprintf(DebugFile,'No scattering event is found. \n ');
        end % switch scat_type



        % Other termination conditions

        if(strcmpi(Type,'Transient'))
            if(t0 >= time_points(end))
                finished = true;
            end % if(t0 >= time_points(end))

        elseif (strcmpi(Type,'Steady'))
            if(Scatt_count > max_scat)
                finished = true;
            end % if(Scatt_count > max_scat)

        end % if(strcmpi(Type,

    end % while ~finished

end % for ii=labindex:numlabs:N % loop over N particles

time = toc;

labBarrier;

fclose(prog_ID);

fprintf(DebugFile,'The calculation is done\n');

%% Collecting all data and cosolidating results

try % For debugging issues in collecting the data and writing it to the files

    if labindex == 1
        for ii=2:numlabs %并行程序合并数据
            GetT = labReceive(ii,1);
            GetQx = labReceive(ii,2);
            GetQy = labReceive(ii,3);
            GetQz = labReceive(ii,4);
            Getprob = labReceive(ii,5);
            
            T = T + GetT;
            Qx = Qx + GetQx;
            Qy = Qy + GetQy;
            Qz = Qz + GetQz;
            prob = prob + Getprob;
            
        end % for ii=2:numlabs
        
    else
        labSend(T,1,1);
        labSend(Qx,1,2);
        labSend(Qy,1,3);
        labSend(Qz,1,4);
        labSend(prob,1,5);
        
    end % if labindex == 1
    
    % Writing all results to txt files
    
    if labindex == 1
        
        Tempfile = fopen(['T' num2str(Teq) '.txt'], 'w');
        Qxfile = fopen(['Qx' num2str(Teq) '.txt'], 'w');
        Qyfile = fopen(['Qy' num2str(Teq) '.txt'], 'w');
        Qzfile = fopen(['Qz' num2str(Teq) '.txt'], 'w');
        
        if(strcmpi(Type,'Transient'))
            data_points = length(time_points);
            add_T = Teq;
            disp('add_T');
            disp(add_T);
        elseif (strcmpi(Type, 'Steady'))
            data_points = Nmodes;
            add_T = 0;
        end % if(strcmpi(Type,
        
        for jj=1:noDetect
            for kk=1:data_points
                fprintf(Tempfile, '%15.5e', T(jj,kk) + add_T);
                fprintf(Qxfile, '%15.5e', Qx(jj,kk));
                fprintf(Qyfile, '%15.5e', Qy(jj,kk));
                fprintf(Qzfile, '%15.5e', Qz(jj,kk));
                
            end % for kk=1:data_points
            
            fprintf(Tempfile, '\n');
            fprintf(Qxfile, '\n');
            fprintf(Qyfile, '\n');
            fprintf(Qzfile, '\n');
            
        end % for jj=1:noDetect
        
        fclose(Tempfile);
        fclose(Qxfile);
        fclose(Qyfile);
        fclose(Qzfile);
        
        % Writing down detector locations 
        detectfile = fopen('detector_location.txt','w');
        
        for jj=1:noDetect
            fprintf(detectfile, '%12.5e %12.5e %12.5e %12.5e %12.5e %12.5e \n', Detector(jj,:));
        end % for jj=1:noDetect
        
        fclose(detectfile);
        
        fid = fopen('problem_count.txt','w');
        fprintf(fid, '%d\n', prob);
        fclose(fid);
        
    end % if labindex == 1
        
        
    
catch e
    fprintf(DebugFile,'Some problem occured in runtime, terminating the run and saving results till now. \n');
    fprintf(DebugFile,'The error information is as follows \n');
    fprintf(DebugFile,'The identifier was: \n %s \n', e.identifier);
    fprintf(DebugFile,'The error message was : \n %s \n', e.message);
    fprintf(DebugFile,'\n');
    
end % try % For debugging issues in collecting the data and writing it to the files
    
fclose(DebugFile);



end % function [time]=BTE_solution_3D(varargin)


