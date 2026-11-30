function atomic(file,result)
% MAT v7 keeps small per-draw caches readable by MATLAB and independent audits.
tmp=[file '.tmp.mat'];save(tmp,'result','-v7');movefile(tmp,file,'f');
end
