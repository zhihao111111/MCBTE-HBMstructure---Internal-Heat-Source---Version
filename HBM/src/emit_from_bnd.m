function [psign,Vx,Vy,Vz,x0,y0,z0] = emit_from_bnd(jj,Pres_index,Props,Out_bnd_data,Normals,speed,Teq)

    %{
      This method assigns initial properties to a computational particle when it is emitted from one of the prescribed boundaries.
      'jj' tells information about which boundary the particle will originate from 当计算粒子从规定的边界发射时，该方法赋予其初始属性。
'jj'表示粒子将从哪个边界产生的信息     
    %}
    
    
% jj is the relative index of origination boundary among Prescribed boundaries.
% Pres_index stores indices of all the prescribed boundaries
    
    origin = Pres_index(jj);
    R1 = rand();
    R2 = rand();
    
    % calculating initial location of particle
    switch origin
      
      case 1
         % its xz plane %Pres_index(jj)==1时，说明此边界（面）是在xz平面上
         %在xz平面上，y坐标是0，其他的x坐标和z坐标是在计算区域（边界面）内随机选择的
        x0 = R1*Out_bnd_data(1);
        y0 = 0;
        z0 = R2*Out_bnd_data(3);
        
      case 2
        % its yz plane
        x0 = Out_bnd_data(1);
        y0 = R1*Out_bnd_data(2);
        z0 = R2*Out_bnd_data(3);
        
      case 3
        % its xz plane
        x0 = R1*Out_bnd_data(1);
        y0 = Out_bnd_data(2);
        z0 = R2*Out_bnd_data(3);
        
      case 4
        % its yz plane
        x0 = 0;
        y0 = R1*Out_bnd_data(2);
        z0 = R2*Out_bnd_data(3);
        
      case 5
        % its z=0 plane
        x0 = R1*Out_bnd_data(1);
        y0 = R2*Out_bnd_data(2);
        z0 = 0;
        
      case 6
        % its z=max_z plane
        x0 = R1*Out_bnd_data(1);
        y0 = R2*Out_bnd_data(2);
        z0 = Out_bnd_data(3);
        
    end % switch jj
    
    Tbc = Props(jj,2); %Tbc是等温边界的温度    
    
    % Calculating initial travelling directions 计算粒子初始方向
    % MCBTE文献3.2.2节公式37，不过这里的Theta和phi和文献中的似乎反了，这里的Theta是文献中的phi
    Theta = 2*pi()*rand();
    U = rand();
    cos_phi = sqrt(U);
    sin_phi = sqrt(1-U);
    
    VX = speed*cos_phi; %粒子群速度V的X方向分量
    VY = speed*sin_phi*cos(Theta);
    VZ = speed*sin_phi*sin(Theta);
    
    % Orienting so that emitted properly.
    Rot = Orient([1;0;0],(Normals(jj,:))');%语法：B = A' 计算 A 的复共轭转置。
    V_new = Rot*[VX;VY;VZ];
    Vx=V_new(1); Vy=V_new(2); Vz=V_new(3);
    
    psign = sign(Tbc-Teq); 
%{
Y = sign(x) 返回与 x 大小相同的数组 Y，其中 Y 的每个元素是：
1，前提是 x 的对应元素大于 0。
0，前提是 x 的对应元素等于 0。
-1，前提是 x 的对应元素小于 0。
x./abs(x)，前提是 x 为复数
%}
    
end % function          
