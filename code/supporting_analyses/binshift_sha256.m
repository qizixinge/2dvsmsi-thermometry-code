function h = binshift_sha256(file)
%BINSHIFT_SHA256  SHA-256 of a file as lower-case hex (Java MessageDigest).  Part of binshift_sensitivity.m.
fid = fopen(file,'r');
if fid < 0, error('binshift:Hash','Cannot open %s. Fix: wait for the sync client and rerun.',file); end
b = fread(fid,inf,'*uint8');  fclose(fid);
md = java.security.MessageDigest.getInstance('SHA-256');
if ~isempty(b), md.update(typecast(b,'int8')); end
d = typecast(md.digest(),'uint8');
h = lower(reshape(dec2hex(d,2)',1,[]));
end
