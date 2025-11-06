function index = select_mode(cumul,Nmodes)
%SELECT_MODE - This function randomly draws an index within a cumulative
%distribution. The distribution of the indexes follows the probability
%density function from which the cumulative distribution is generated.
%   The cumulative distribution cumul must be a 1D array with increasing
%   values. Nmodes is the length of the array.该函数在累积分布中随机绘制索引。
%指标的分布遵循概率密度函数，由此产生累积分布。累积分布cumul必须是一个数值递增的1D数组。Nmodes是数组的长度。

    R = rand();
    i1 = 0;
    i3 = Nmodes;
    i2 = floor((i1+i3)/2);
    
    while (i3-i1>1)
        
        if R<cumul(i2)/cumul(Nmodes)
            i3  = i2;
            i2 = floor((i1+i3)/2);
        else
            i1 = i2;
            i2 = floor((i1+i3)/2);
        end
    end
    index = i3;        
    
end
