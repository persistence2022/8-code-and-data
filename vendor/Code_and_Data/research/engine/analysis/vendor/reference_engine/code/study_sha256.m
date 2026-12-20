function h=study_sha256(content,isFile)
if nargin<2,isFile=false;end
if isFile
    fid=fopen(content,'rb');assert(fid>=0);c=onCleanup(@()fclose(fid));b=fread(fid,inf,'*uint8');
else,b=unicode2native(char(content),'UTF-8');end
md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
