function [img4i] = dataSOS(rawdatahd,necho,nsa,bins,pff)
v=analysis_variant();
[img4i,~] = binshift_dataSOS(rawdatahd,necho,nsa,bins,pff,v.s,'kspace');
end
