function pilot_status(c,status,reason)
f=fopen(fullfile(c.pilotRoot,'RUN_STATUS.txt'),'w');fprintf(f,'Status: %s\nReason: %s\nUpdated_UTC: %s\n',status,reason,char(datetime('now','TimeZone','UTC')));fclose(f);
end
