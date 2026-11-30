function time=times(name)
switch name
 case 'PILOT720',ranges={'2025-04-01','2025-05-01'};
 case 'MAM',ranges={'2025-04-01','2025-06-01';'2026-03-01','2026-04-01'};
 case 'JJA',ranges={'2025-06-01','2025-09-01'};
 case 'SON',ranges={'2025-09-01','2025-12-01'};
 case 'DJF',ranges={'2025-12-01','2026-03-01'};
 otherwise,error('Unknown window');
end
time=datetime.empty(0,1);time.TimeZone='UTC';
for j=1:size(ranges,1),a=datetime(ranges{j,1},'TimeZone','UTC');b=datetime(ranges{j,2},'TimeZone','UTC');time=[time;(a:hours(1):b-hours(1))'];end
end
