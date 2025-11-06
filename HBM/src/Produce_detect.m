function Detectors = Produce_detect(regions,refinement)
% Input definition
% The simulation domain contains cuboidal regions with lower and upper bound on x, y, and z
% coordinates
% The refinement index indicates the desired level of refinement given by 2^{3n}. Each level of
% refinement produces 8 cells for each region.输入定义仿真域包含x、y和z坐标上有下界和上界的立方体区域，
% 细化指标表示2^{3n}给出的期望细化水平。每个细化级别为每个区域生成8个单元格。
% 每个测量区域是分开划分网格的，因为这些测量区域可能不连在一起。

[row,~] = size(regions); %这里的row是测量区域的数量，判断测量区域的数量是否等于细化因子的数量，必须要相等，因为每个测量区域都需要对应的细化因子
if(row~=length(refinement))
     % Throw exception
end

No_detect = sum(8.^refinement); %sum是把所有测量区域划分的网格数加在一起，每个测量区域都有8.^refinement个网格
Detectors = zeros(No_detect,6); %这里的Detectors数组包含了所有网格的信息，No_detect是网格的标号，后面的6是坐标
%这里得到一个二维数组，二维数组的行是网格标号，二维数组的列有6列，分别是网格的边缘坐标
count =1;
for ii=1:row
    [Add,num] = refine_region(regions(ii,:),refinement(ii,1)); %对于测量区域ii（ii从1到row），和ii对应的细化因子，调用函数构造细化网格
    Detectors(count:(count+num-1),:) = Add;
    count = count + num;
end
