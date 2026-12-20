function core_writejson(file,x)
folder=fileparts(file);if ~isfolder(folder),mkdir(folder);end
f=fopen(file,'w','n','UTF-8');assert(f>0);close=onCleanup(@()fclose(f));
fprintf(f,'%s',jsonencode(x,PrettyPrint=true));
end
