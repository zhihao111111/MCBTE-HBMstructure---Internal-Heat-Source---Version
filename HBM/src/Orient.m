function R = orient(ref, dest)

% This code generates the rotation matrix to rotate a vector ref to vector dest
% This is used many times to orient the velocity vector appropriately when
% emitted or diffusively reflected from a plane此代码生成旋转矩阵来旋转矢量ref到矢量dest。
%当从平面发射或漫反射时，这被多次用于适当地定向速度矢量
% WORKS FOR ANY DIMENSION

% This procedure only works when ref~=-(dest);


if(~all(ref==-dest))
    u = ref/norm(ref);% n = norm(v) 返回向量 v 的欧几里德范数。此范数也称为 2-范数、向量模或欧几里德长度。
    v = dest/norm(dest);
    N = length(u);
    S = reflection(eye(N),v+u); % SU=-v; Sv=-u;
    R = reflection(S,v);        % v=Su;
else
    R = -eye(length(ref));
end
