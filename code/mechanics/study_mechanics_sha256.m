function h=study_mechanics_sha256(content,isFile)

if nargin<2,isFile=false;end
if isFile
 fid=fopen(content,'rb');assert(fid>=0,'study:HashInput','Cannot open hash input.');c=onCleanup(@()fclose(fid));
 bytes=fread(fid,inf,'*uint8');
else,bytes=unicode2native(char(content),'UTF-8');end
md=java.security.MessageDigest.getInstance('SHA-256');if ~isempty(bytes),md.update(bytes);end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
