function D=comparison_design(suite)
%COMPARISON_DESIGN One row per job. Each extreme job returns both G5 and G6.
suite=validatestring(suite,{'ultra','extreme','high'});
rows=[];
switch suite
    case 'ultra'
        for c=1:2
            for z=1:2
                for g=1:4
                    rows(end+1,:)=[c z g 0 160*z+24 NaN NaN 50];
                end
            end
        end
        for g=1:4
            rows(end+1,:)=[1 1 g .75 184 NaN NaN 50];
        end
    case 'extreme'
        rows=[1 1 5 0 184 NaN NaN 50; 1 2 5 0 344 NaN NaN 50; ...
              1 1 5 .75 184 NaN NaN 50];
    case 'high'
        for rho=[0 .75]
            for phi=[.25 .75]
                for s=[0 .3 .6]
                    for n=[400 800]
                        rows(end+1,:)=[NaN NaN NaN rho n phi s 100];
                    end
                end
            end
        end
end
D=array2table(rows,'VariableNames',{'caseId','sizeId','group','rho','n','phi','s','reps'});
D=addvars(D,(1:height(D))','Before',1,'NewVariableNames','id');
end
