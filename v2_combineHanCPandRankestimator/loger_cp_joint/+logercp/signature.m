function sig = signature(c)
%SIGNATURE Exact source text snapshot, excluding location and display flags.
settings=rmfield(c,{'deps','outputDir','verbose','makePlots','resume','retainData'});
sources={}; roots={c.deps.jointRoot,c.deps.logerRoot,c.deps.hanRoot};
folders={'+logercp','+loger','+cpfm'};
for k=1:3
    files=dir(fullfile(roots{k},folders{k},'*.m'));
    [~,ix]=sort({files.name}); files=files(ix);
    for j=1:numel(files)
        sources(end+1,:)={[folders{k},'/',files(j).name],fileread(fullfile(files(j).folder,files(j).name))}; %#ok<AGROW>
    end
end
files=dir(fullfile(c.deps.jointRoot,'*.m'));
[~,ix]=sort({files.name}); files=files(ix);
for j=1:numel(files)
    sources(end+1,:)={files(j).name,fileread(fullfile(files(j).folder,files(j).name))}; %#ok<AGROW>
end
sig=struct('settings',settings,'sources',{sources});
end
