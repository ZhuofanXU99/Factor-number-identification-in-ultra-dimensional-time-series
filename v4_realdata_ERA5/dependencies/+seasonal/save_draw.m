function save_draw(file,draw,key)
tmp=[file '.partial'];save(tmp,'draw','key','-v7');movefile(tmp,file,'f');
end
