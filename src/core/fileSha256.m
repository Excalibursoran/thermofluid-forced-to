function h = fileSha256(fn)
% fileSha256  SHA-256 of a file's bytes, as lower-case hex (same as sha256sum).
%   Used to bind every saved run to the exact source that produced it.
fid = fopen(fn, 'r');
assert(fid > 0, 'fileSha256:open', '无法打开 %s', fn);
b = fread(fid, inf, '*uint8');
fclose(fid);
md = java.security.MessageDigest.getInstance('SHA-256');
if ~isempty(b); md.update(typecast(b(:), 'int8')); end
d = typecast(md.digest(), 'uint8');
h = lower(reshape(dec2hex(d, 2).', 1, []));
end
