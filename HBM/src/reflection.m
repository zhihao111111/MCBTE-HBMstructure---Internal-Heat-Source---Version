function out_vec = reflection(in_vec,n)

% reflection from a plane having normal n. (any dimension will do)
% householder transformation从具有法向n(任何维度都可以)的平面反射
out_vec = in_vec - 2*n*(n'*in_vec)/(n'*n); %对应了MCBTE文献公式48
