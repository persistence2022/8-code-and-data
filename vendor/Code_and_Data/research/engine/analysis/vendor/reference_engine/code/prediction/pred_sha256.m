function h=pred_sha256(value,isFile)
if nargin<2,isFile=false;end
if isFile
 f=fopen(value,'rb');assert(f>=0,'Prediction:File','Cannot open file.');clean=onCleanup(@()fclose(f));bytes=fread(f,inf,'*uint8');
else,bytes=unicode2native(char(value),'UTF-8');end
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
