function hash=core_file_hash(file)

fid=fopen(file,'rb');assert(fid>=0,'study:UnreadableHashInput','Cannot read %s',file);
guard=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true
 b=fread(fid,1024*1024,'*uint8');if isempty(b),break;end;md.update(b);
end
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
