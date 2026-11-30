function h=hash_file(path)
%HASH_FILE SHA256 helper; returns a stable digest for a source file.
[s,x]=system(['sha256sum "' char(path) '"']); if s~=0, h='unavailable'; else, h=strtok(x); end
end
