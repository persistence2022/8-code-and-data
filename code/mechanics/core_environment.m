function r=core_environment(stageRoot)
out=fullfile(stageRoot,'checks','mechanics');if ~isfolder(out),mkdir(out);end
r=struct('MATLABVersion',version,'Release',version('-release'),'Computer',computer,'MATLABLicenseTest',license('test','MATLAB'),...
 'UTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss''Z''')));
f=fopen(fullfile(out,'current_environment.json'),'w');fprintf(f,'%s',jsonencode(r,PrettyPrint=true));fclose(f);disp(r);assert(r.MATLABLicenseTest==1);
end
