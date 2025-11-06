c = parcluster(); % creating parallel cluster
job = createCommunicatingJob(c,'Type','SPMD'); % creating communicating job
job.AutoAttachFiles = true;
Dir = '/fs1/home/nanoheat/zzh/matlab_hbm/2025.2.26lunwenshuju/inbnd-flux/trans/spec=0/0.8/5.34e17'; % location of input files and where the output will be written
src = '/fs1/home/nanoheat/zzh/matlab_hbm/2025.2.26lunwenshuju/src'; % Location of the source files

set(job,'AdditionalPaths',{Dir,src});

job.NumWorkersRange = 36; % Number of processors to be used.

task = createTask(job,@BTE_solution_3D,1,{300}); % creating taks. 300 is a dummy number.

submit(job);