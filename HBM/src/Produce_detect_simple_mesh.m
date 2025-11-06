function Detectors = Produce_detect_simple_mesh(regions,define_mesh)
% 自定义的简单划分网格函数
[row,~] = size(regions);
mesh_x = define_mesh(1,1);
mesh_y = define_mesh(1,2);
mesh_z = define_mesh(1,3);

disp({'mesh_num';mesh_x;mesh_y;mesh_z});

No_detect = mesh_x * mesh_y * mesh_z;
Detectors = zeros(No_detect,6); %这里的Detectors数组包含了所有网格的信息，No_detect是网格的标号，后面的6是坐标
%这里得到一个二维数组，二维数组的行是网格标号，二维数组的列有6列，分别是网格的边缘坐标

X0=regions(1,1); X1=regions(1,2); DX = (X1-X0)/mesh_x;
Y0=regions(1,3); Y1=regions(1,4); DY = (Y1-Y0)/mesh_y;
Z0=regions(1,5); Z1=regions(1,6); DZ = (Z1-Z0)/mesh_z;

count =1;
for nz=1:mesh_z
    for ny=1:mesh_y
        for nx=1:mesh_x
            Detectors(count,:) = [X0+(nx-1)*DX,X0+nx*DX,Y0+(ny-1)*DY,Y0+ny*DY,Z0+(nz-1)*DZ,Z0+nz*DZ];
            count = count+1;
        end
    end
end
%disp('Detectors');
%disp(Detectors);

    

