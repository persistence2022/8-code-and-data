function core_write_json(file,obj)
f=fopen(file,'w');assert(f>=0);clean=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(obj,PrettyPrint=true));
end
