function seed = seed_for(base,namespace,sizeId,caseId,rep)
%SEED_FOR Disjoint seeds: namespace 0 calibration, 1 data, 2 GOE.
validateattributes(namespace,{'numeric'},{'scalar','integer','>=',0,'<=',2});
validateattributes(sizeId,{'numeric'},{'scalar','integer','>=',1,'<=',99});
validateattributes(caseId,{'numeric'},{'scalar','integer','>=',0,'<=',99});
validateattributes(rep,{'numeric'},{'scalar','integer','>=',1,'<=',9999});
seed=base+namespace*100000000+(sizeId-1)*1000000+caseId*10000+rep;
if seed<0 || seed>2^32-1, error('loger:SeedOverflow','Seed is outside the twister range.'); end
end
